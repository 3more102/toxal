"""Toxal desktop front end for the versioned thermal solver process."""
import csv
from dataclasses import dataclass
import os
import hashlib
from html import escape
import math
from pathlib import Path
import shutil
import stat
import subprocess
import sys
import tempfile
from zipfile import BadZipFile
from zlib import error as CompressionError

from PySide6.QtCore import QIODevice, QProcess, QSaveFile, QSettings, Qt, Signal
from PySide6.QtGui import QAction, QKeySequence
from PySide6.QtWidgets import (
    QApplication, QFileDialog, QLabel, QMainWindow, QMessageBox, QPlainTextEdit,
    QProgressBar, QSplitter, QToolBar, QVBoxLayout, QWidget,
)

from . import DISPLAY_NAME
from .editor import ModelEditor
from .field import FieldView, NodalField
from .install_check import probe_runner
from .mesh_inspection import MeshInspection, _reals, _uint
from .mesh_study import MeshStudyDialog
from .step_study import StepStudyDialog
from .study_bundle import restore_project, write_study_bundle


# Match the native thermal project reader.
_PROJECT_LIMIT = 64 * 1024


_STRUCTURED_RESULT_KEYS = (
    "project", "study", "nodes", "tetrahedra", "iterations", "initial_residual", "residual",
    "min_K", "max_K", "generated_W", "neumann_out_W", "convection_out_W", "fixed_out_W",
    "balance_defect_W", "max_free_residual_W",
)


def _structured_result(payload):
    if len(payload) > 4096:
        raise ValueError("Oversized structured solver summary.")
    lines = payload.decode("ascii").splitlines()
    if (len(lines) != len(_STRUCTURED_RESULT_KEYS) + 1 or lines[0] != "TOXAL_RESULT 1"):
        raise ValueError("Unsupported structured solver summary.")
    data = {}
    for index, (key, line) in enumerate(zip(_STRUCTURED_RESULT_KEYS, lines[1:])):
        name, sep, value = line.partition(" ")
        if not sep or name != key or len(value.split()) != 1:
            raise ValueError("Unexpected structured solver summary record.")
        if index < 2:
            data[key] = value
        elif index < 5:
            data[key] = _uint(value)
        else:
            data[key] = _reals(value, 1)[0]
    if any(data[key] < 0 for key in ("initial_residual", "residual", "max_free_residual_W")):
        raise ValueError("Negative residual in structured solver summary.")
    # Native diagnostics compute the defect before rounding each term to
    # double. Check the signed identity, not that the measured defect is zero.
    terms = (data["generated_W"], -data["neumann_out_W"], -data["convection_out_W"],
             -data["fixed_out_W"], -data["balance_defect_W"])
    scale = max(map(abs, terms))
    if scale and abs(math.fsum(term / scale for term in terms)) > 8 * (math.ulp(scale) / scale):
        raise ValueError("Inconsistent signed heat balance in structured solver summary.")
    return lines, data


def _verify_box_convergence(data, settings):
    limit, relative, absolute = settings
    limit = _uint(limit)
    relative = _reals(relative, 1)[0]
    absolute = _reals(absolute, 1)[0]
    if limit == 0 or min(relative, absolute) < 0 or max(relative, absolute) == 0:
        raise ValueError("Invalid convergence settings in staged box project.")
    if data["iterations"] > limit:
        raise ValueError("Solver summary exceeds the staged iteration limit.")
    initial, residual = data["initial_residual"], data["residual"]
    # Match the native CG's round-trip double serialization and stopping rule.
    tolerance = max(absolute, relative * initial)
    if not math.isfinite(tolerance) or residual > tolerance:
        raise ValueError("Solver summary does not meet the staged convergence tolerance.")
    if data["iterations"] == 0 and residual != initial:
        raise ValueError("Solver summary reports a residual change over zero iterations.")
    if data["iterations"] > 0 and initial <= tolerance:
        raise ValueError("Solver summary iterated despite an already converged initial residual.")


def find_runner(explicit):
    if explicit:
        return str(Path(explicit).resolve())
    settings = QSettings()
    saved = settings.value("solver/verified_path", "")
    if saved and Path(saved).is_file():
        return saved
    name = "toxal-run.exe" if os.name == "nt" else "toxal-run"
    for candidate in (Path(sys.executable).with_name(name), Path(sys.argv[0]).resolve().with_name(name)):
        if candidate.is_file():
            return str(candidate)
    # Older versions saved selections without ever launching them. Keep their
    # old priority until the user chooses a runner that passes the version probe.
    legacy = settings.value("solver/path", "")
    return legacy if legacy and Path(legacy).is_file() else shutil.which(name)


@dataclass(frozen=True)
class PendingBoxStudy:
    workspace: tempfile.TemporaryDirectory
    project: Path
    vtk: Path
    geometry: tuple[str, ...]
    fixed_temperatures: tuple[tuple[str, str], ...]
    solver_settings: tuple[str, str, str]
    source_density: str
    input_digest: dict


class Window(QMainWindow):
    study_finished = Signal(bool)
    mesh_inspection_finished = Signal(bool)

    def __init__(self, runner=None):
        super().__init__()
        self.runner = find_runner(runner)
        self.workspace = tempfile.TemporaryDirectory(prefix="toxal-thermal-")
        self.snapshot = Path(self.workspace.name) / "snapshot.toxal"
        self.study_workspace = None
        self.pending_study = None
        self.study_project = None
        self.study_output = None
        self.study_input_digest = self.study_field_digest = None
        self.vtk = None
        self.path = None
        self.project_fingerprint = None
        self.dirty = False
        self.loading = False
        self.job = None
        self.mesh_path = None
        self.cancelled = False
        self.editor = ModelEditor()
        self.view = FieldView()
        self.summary = QLabel()
        self.summary.setWordWrap(True)
        self.result_notice = QLabel("Showing the previous accepted study. The latest solve did not complete.")
        self.result_notice.setWordWrap(True)
        self.result_notice.hide()
        self.console = QPlainTextEdit()
        self.console.setReadOnly(True)
        self.console.setAccessibleName("Solver diagnostics")
        self.console.setMaximumBlockCount(80)
        self.console.setMaximumHeight(95)
        self.mesh_details = QPlainTextEdit()
        self.mesh_details.setAccessibleName("Mesh inspection metadata")
        self.mesh_details.setReadOnly(True)
        self.mesh_details.setMaximumHeight(210)
        self.mesh_details.hide()
        result = QWidget()
        layout = QVBoxLayout(result)
        layout.addWidget(self.view, 1)
        layout.addWidget(self.summary)
        layout.addWidget(self.result_notice)
        layout.addWidget(self.mesh_details)
        layout.addWidget(self.console)
        split = QSplitter(Qt.Orientation.Horizontal)
        split.addWidget(self.editor)
        split.addWidget(result)
        split.setSizes([410, 650])
        self.setCentralWidget(split)
        self.resize(1080, 690)
        self.activity = QProgressBar()
        self.activity.setRange(0, 0)
        self.activity.setMaximumWidth(110)
        self.statusBar().addPermanentWidget(self.activity)
        self.activity.hide()

        files = self.menuBar().addMenu("&File")
        study = self.menuBar().addMenu("&Study")
        toolbar = QToolBar("Project and study")
        toolbar.setMovable(False)
        self.addToolBar(toolbar)

        def action(menu, title, callback, shortcut=None, on_toolbar=False):
            item = QAction(title, self)
            if shortcut:
                item.setShortcut(QKeySequence(shortcut))
            item.triggered.connect(callback)
            menu.addAction(item)
            if on_toolbar:
                toolbar.addAction(item)
            return item

        self.new_action = action(files, "New", self.new_project, QKeySequence.StandardKey.New, True)
        self.open_action = action(files, "Open…", self.open_dialog, QKeySequence.StandardKey.Open, True)
        self.save_action = action(files, "Save", self.save, QKeySequence.StandardKey.Save, True)
        self.save_as_action = action(files, "Save as…", self.save_as, QKeySequence.StandardKey.SaveAs)
        self.export_action = action(files, "Export result VTK…", self.export_dialog)
        self.slice_export_action = action(files, "Export visible slice CSV…", self.export_slice_dialog)
        self.copy_summary_action = action(files, "Copy study summary", self.copy_study_summary)
        self.step_action = action(files, "Convert STEP with Gmsh…", self.convert_step_dialog)
        self.mesh_action = action(files, "Inspect Gmsh mesh…", self.inspect_mesh_dialog, on_toolbar=True)
        self.bundle_action = action(files, "Export study bundle…", self.export_bundle_dialog)
        self.restore_action = action(files, "Restore project from study ZIP…", self.restore_bundle_dialog)
        toolbar.addSeparator()
        self.run_action = action(study, "Solve", self.start_solve, "F5", True)
        self.mesh_solve_action = action(study, "Solve imported Gmsh mesh…", self.mesh_solve_dialog)
        self.cancel_action = action(study, "Cancel solve", self.cancel, "Esc", True)
        self.runner_action = action(study, "Locate solver…", self.choose_runner)
        self.editor.changed.connect(self._edited)
        self._controls()
        self.statusBar().showMessage("Ready" if self.runner else "Choose the installed toxal-run under Study → Locate solver.")

    def _controls(self):
        idle = self.job is None
        self.editor.setEnabled(idle)
        for action in (self.new_action, self.open_action, self.save_action, self.save_as_action,
                       self.restore_action, self.run_action, self.runner_action, self.mesh_action, self.mesh_solve_action, self.step_action):
            action.setEnabled(idle)
        self.cancel_action.setEnabled(not idle and not self.cancelled)
        self.cancel_action.setText("Cancel inspection" if self.mesh_path else "Cancel solve")
        has_result = idle and self.view.canvas.field is not None and self.study_output is not None
        self.export_action.setEnabled(has_result)
        self.slice_export_action.setEnabled(has_result)
        self.bundle_action.setEnabled(has_result)
        self.copy_summary_action.setEnabled(has_result)
        self.activity.setVisible(not idle)
        name = self.path.name if self.path else "Untitled"
        self.setWindowTitle(f"{name}{' *' if self.dirty else ''} — {DISPLAY_NAME}")

    def _clear_result(self):
        self.view.set_field(None)
        self.summary.clear()
        self.result_notice.hide()
        self.study_project = self.vtk = self.study_output = None
        self.study_input_digest = self.study_field_digest = None
        if self.study_workspace is not None:
            self.study_workspace.cleanup()
            self.study_workspace = None

    def _edited(self):
        if not self.loading:
            self.dirty = True
            self._clear_result()
            self._controls()
            self.statusBar().showMessage("Model edited")

    def _error(self, error):
        message = str(error).strip()
        self.console.appendPlainText(message)
        self.statusBar().showMessage(message)

    def choose_runner(self):
        folder = str(Path(self.runner).parent) if self.runner else ""
        path, _ = QFileDialog.getOpenFileName(self, "Locate the installed toxal-run", folder)
        if not path:
            return False
        ok, details = probe_runner(path)
        if not ok:
            self._error(f"Solver was not changed. {details}")
            return False
        # Only the user's successful choice replaces the active runner and
        # persistent preference. Never select an executable from project data.
        self.runner = path
        settings = QSettings()
        settings.setValue("solver/verified_path", path)
        settings.remove("solver/path")
        settings.sync()
        if settings.status() == QSettings.Status.NoError:
            self.statusBar().showMessage(f"Solver selected: {details}")
        else:
            self._error(f"Solver selected for this session: {details}. The preference could not be saved.")
        return True

    def _runner_ready(self):
        if self.runner:
            try:
                if Path(self.runner).is_file():
                    return True
            except OSError:
                pass
            self._error("The selected solver is unavailable. Locate the installed toxal-run to continue.")
        return self.choose_runner()

    def _invoke(self, *args):
        result = subprocess.run([self.runner, *map(str, args)], capture_output=True,
                                encoding="utf-8", errors="replace", timeout=15,
                                creationflags=getattr(subprocess, "CREATE_NO_WINDOW", 0))
        if result.returncode:
            raise ValueError(result.stderr.strip() or f"Solver exited with code {result.returncode}.")
        return result.stdout

    def _discard_or_save(self):
        if not self.dirty:
            return True
        buttons = QMessageBox.StandardButton
        choice = QMessageBox.question(self, "Unsaved project", "Save the current project?",
                                      buttons.Save | buttons.Discard | buttons.Cancel, buttons.Save)
        return choice == buttons.Discard or (choice == buttons.Save and self.save())

    def new_project(self):
        if not self._discard_or_save():
            return
        self.loading = True
        try:
            self.editor.reset_model()
        finally:
            self.loading = False
        self.path = None
        self.project_fingerprint = None
        self.dirty = False
        self._clear_result()
        self.console.clear()
        self._controls()
        self.statusBar().showMessage("New thermal project")

    def open_dialog(self):
        path, _ = QFileDialog.getOpenFileName(self, "Open thermal project", "", "TOXAL projects (*.toxal);;Legacy projects (*." + bytes.fromhex("6e6f7661").decode("ascii") + ")")
        if path and self._discard_or_save():
            self.open_path(Path(path))

    @staticmethod
    def _read_project(path):
        if not stat.S_ISREG(path.stat().st_mode):
            raise ValueError("Thermal project must be a regular file.")
        with path.open("rb") as source:
            payload = source.read(_PROJECT_LIMIT + 1)
        if len(payload) > _PROJECT_LIMIT:
            raise ValueError("Thermal project exceeds 64 KiB.")
        return payload

    def _project_fingerprint(self, path):
        return hashlib.sha256(self._read_project(path)).digest()

    def open_path(self, path):
        if not self._runner_ready():
            return False
        try:
            payload = self._read_project(path)
            fingerprint = hashlib.sha256(payload).digest()
            # Bind the editor to the bytes used for the fingerprint. Running
            # show against the original path could parse a transient version
            # that disappears before the second fingerprint check.
            with tempfile.TemporaryDirectory(prefix="open-", dir=self.workspace.name) as work:
                staged = Path(work) / "project.toxal"
                staged.write_bytes(payload)
                canonical = self._invoke("show", staged)
            if self._project_fingerprint(path) != fingerprint:
                raise ValueError("Project file changed while opening. Try again.")
            self.loading = True
            self.editor.load_canonical(canonical)
        except (ValueError, IndexError, OSError, subprocess.TimeoutExpired) as error:
            self._error(error)
            return False
        finally:
            self.loading = False
        self.path = path
        self.project_fingerprint = fingerprint
        self.dirty = False
        self._clear_result()
        self.console.clear()
        self._controls()
        self.statusBar().showMessage("Opened project")
        return True

    def save(self):
        return self.save_to(self.path) if self.path else self.save_as()

    def save_as(self):
        path, _ = QFileDialog.getSaveFileName(self, "Save thermal project", str(self.path or "untitled.toxal"),
                                               "TOXAL projects (*.toxal)")
        destination = self._dialog_destination(path, ".toxal", operation="save")
        return destination is not None and self.save_to(destination)

    def save_to(self, path):
        if not self._runner_ready():
            return False
        try:
            # Detect edits made before Save; this check is not a filesystem lock.
            if self.path is not None and path.resolve() == self.path.resolve():
                try:
                    current = self._project_fingerprint(path)
                except (FileNotFoundError, ValueError):
                    current = None
                if current is None or current != self.project_fingerprint:
                    raise ValueError("Project file changed or was removed on disk. "
                                     "Use Save as to keep your edits in a new file.")
            self.snapshot.write_text(self.editor.text(focus_error=True), encoding="ascii")
            self._invoke("save-as", self.snapshot, path)
            fingerprint = self._project_fingerprint(path)
        except (ValueError, OSError, subprocess.TimeoutExpired) as error:
            self._error(error)
            return False
        self.path = path
        self.project_fingerprint = fingerprint
        self.dirty = False
        self._controls()
        self.statusBar().showMessage("Saved project")
        return True

    def _show_solve_failure(self):
        if self.study_output is not None:
            self.result_notice.show()
            status = self.statusBar().currentMessage().rstrip(".")
            self.statusBar().showMessage(f"{status}. Showing the previous accepted study.")

    def start_solve(self):
        if self.job is not None or not self._runner_ready():
            return
        self.console.clear()
        workspace = None
        try:
            serialized = self.editor.text(focus_error=True).encode("ascii")
            geometry = tuple(self.editor.fields[key].text().strip()
                             for key in ("nx", "ny", "nz", "lx", "ly", "lz"))
            workspace = tempfile.TemporaryDirectory(prefix="study-", dir=self.workspace.name)
            job_path = Path(workspace.name)
            project = job_path / "project.toxal"
            vtk = job_path / "solution.vtk"
            project.write_bytes(serialized)
            digest = {"bytes": len(serialized), "sha256": hashlib.sha256(serialized).hexdigest()}
            fixed_temperatures = tuple(
                (side, value.text().strip())
                for side, (condition, value, _) in self.editor.sides.items()
                if condition.currentData() == "temperature"
            )
            solver_settings = tuple(self.editor.fields[key].text().strip()
                                    for key in ("iterations", "relative", "absolute"))
            self.pending_study = PendingBoxStudy(
                workspace, project, vtk, geometry, fixed_temperatures, solver_settings,
                self.editor.fields["source"].text().strip(), digest)
        except (OSError, ValueError) as error:
            if workspace is not None:
                workspace.cleanup()
            self._error(error)
            self._show_solve_failure()
            self._controls()
            return
        self._start_job(["solve", str(project), "--vtk", str(vtk)],
                        "Solving stationary heat conduction…")

    def convert_step_dialog(self):
        if self.job is not None or not self._runner_ready():
            return
        path, _ = QFileDialog.getOpenFileName(self, "Convert a STEP solid", "",
                                             "STEP solids (*.step *.stp)")
        if not path:
            return
        gmsh, _ = QFileDialog.getOpenFileName(
            self, "Select the trusted installed Gmsh executable", shutil.which("gmsh") or "")
        if not gmsh:
            self.statusBar().showMessage("STEP conversion needs a separately installed Gmsh.")
            return
        dialog = StepStudyDialog(self, self.runner, gmsh, Path(path), self._atomic_export)
        try:
            dialog.exec()
        finally:
            dialog.deleteLater()

    def mesh_solve_dialog(self):
        if self.job is not None or not self._runner_ready():
            return
        path, _ = QFileDialog.getOpenFileName(self, "Solve imported Gmsh mesh", "", "Gmsh meshes (*.msh)")
        if path:
            dialog = MeshStudyDialog(self, self.runner, Path(path), self._atomic_export)
            try:
                dialog.exec()
            finally:
                dialog.deleteLater()

    def inspect_mesh_dialog(self):
        path, _ = QFileDialog.getOpenFileName(self, "Inspect Gmsh mesh", "", "Gmsh meshes (*.msh)")
        if path:
            self.inspect_mesh(Path(path))

    def inspect_mesh(self, path):
        if self.job is not None or not self._runner_ready():
            return
        self.mesh_details.clear()
        self.mesh_details.hide()
        self.mesh_path = path
        self._start_job(["inspect-mesh", str(path)], "Inspecting Gmsh mesh…")

    def _start_job(self, arguments, status):
        self.cancelled = False
        job = QProcess(self)
        self.job = job
        job.setProgram(self.runner)
        job.setArguments(arguments)
        job.finished.connect(self._finished)
        job.errorOccurred.connect(self._process_error)
        self._controls()
        self.statusBar().showMessage(status)
        job.start()

    def cancel(self):
        if self.job is not None:
            self.cancelled = True
            self._controls()
            self.statusBar().showMessage("Cancelling inspection…" if self.mesh_path else "Cancelling solve…")
            self.job.kill()

    def _process_error(self, error):
        if error == QProcess.ProcessError.FailedToStart and self.job is not None:
            self._error(self.job.errorString())
            self._release_job(False)

    def _finished(self, code, exit_status):
        if self.job is None:
            return
        ok = False
        try:
            if self.cancelled:
                self.statusBar().showMessage("Inspection cancelled" if self.mesh_path else "Solve cancelled")
            elif code != 0 or exit_status != QProcess.ExitStatus.NormalExit:
                diagnostic = bytes(self.job.readAllStandardError()).decode("utf-8", "replace").strip()
                raise ValueError(diagnostic or f"Solver exited with code {code}.")
            elif self.mesh_path is not None:
                metadata = MeshInspection.read(bytes(self.job.readAllStandardOutput()))
                self.mesh_details.setPlainText(metadata.describe(self.mesh_path.name))
                self.mesh_details.show()
                self.statusBar().showMessage("Mesh inspection complete")
                ok = True
            else:
                accepted_output = bytes(self.job.readAllStandardOutput())
                output, data = _structured_result(accepted_output)
                if (data["project"] != self.editor.fields["project"].text().strip() or
                        data["study"] != self.editor.fields["study"].text().strip()):
                    raise ValueError("Result belongs to a different project or study.")
                pending = self.pending_study
                if pending is None:
                    raise ValueError("The staged structured study is no longer active.")
                # A result may only replace the one associated with the same current input.
                current_digest = hashlib.sha256(self.editor.text().encode("ascii")).hexdigest()
                with pending.project.open("rb") as source:
                    staged_digest = hashlib.sha256(source.read(pending.input_digest["bytes"] + 1)).hexdigest()
                if current_digest != pending.input_digest["sha256"] or staged_digest != current_digest:
                    raise ValueError("The structured study input changed while solving.")
                _verify_box_convergence(data, pending.solver_settings)
                divisions = tuple(map(int, pending.geometry[:3]))
                lengths = tuple(map(float, pending.geometry[3:]))
                if (data["nodes"] != math.prod(n + 1 for n in divisions)
                        or data["tetrahedra"] != 6 * math.prod(divisions)):
                    raise ValueError("Mesh counts disagree with the structured solver summary.")
                source = _reals(pending.source_density, 1)[0]
                # Staged boxes have a uniform source. Compute its independent
                # volume integral without an overflowing intermediate product.
                factors = [math.frexp(value) for value in (source, *lengths)]
                try:
                    generated = math.ldexp(math.prod(m for m, _ in factors),
                                           sum(e for _, e in factors))
                except OverflowError as error:
                    raise ValueError("The staged heat generation is out of range.") from error
                if not math.isclose(data["generated_W"], generated, rel_tol=1e-10,
                                    abs_tol=16 * math.ulp(generated) if generated else 0.0):
                    raise ValueError("Solver summary disagrees with the staged heat generation.")
                field = NodalField.read(pending.vtk, divisions)
                field.verify_box_axes(divisions, lengths)
                field.verify_fixed_temperatures(pending.fixed_temperatures)
                # Both native writers serialize the same doubles at round-trip precision.
                if (min(field.values), max(field.values)) != (data["min_K"], data["max_K"]):
                    raise ValueError("Temperature field disagrees with the structured solver summary.")
                size_label = " × ".join(f"{length:.12g}" for length in lengths)
                grid_label = " × ".join(map(str, divisions))
                summary = (
                    f"Box size (X × Y × Z): {size_label} m\n"
                    f"Grid divisions (X × Y × Z): {grid_label}\n"
                    f"{data['nodes']} nodes · {data['tetrahedra']} tetrahedra · {data['iterations']} CG iterations\n"
                    f"Temperature {data['min_K']:.8g} – {data['max_K']:.8g} K\n"
                    f"Generated heat {data['generated_W']:.8g} W · "
                    f"Heat balance defect {data['balance_defect_W']:.4g} W\n"
                    f"Prescribed outward flux power {data['neumann_out_W']:.8g} W · "
                    f"Convective power {data['convection_out_W']:.8g} W · "
                    f"Fixed-temperature power {data['fixed_out_W']:.8g} W\n"
                    "Outward power is positive; negative surface power enters the box."
                )
                # Adopt the new workspace only after its response and field agree.
                if self.study_workspace is not None:
                    self.study_workspace.cleanup()
                self.study_workspace = pending.workspace
                self.study_project = pending.project
                self.vtk = pending.vtk
                self.study_input_digest = pending.input_digest
                self.pending_study = None
                self.view.set_field(field)
                self.study_output = accepted_output
                self.study_field_digest = field.source_digest
                self.summary.setText(summary)
                self.result_notice.hide()
                self.console.setPlainText("\n".join(output))
                self.statusBar().showMessage("Study complete")
                ok = True
        except (OSError, ValueError, KeyError, IndexError) as error:
            self._error(error)
        self._release_job(ok)

    def _release_job(self, ok):
        self.job.deleteLater()
        self.job = None
        inspecting = self.mesh_path is not None
        self.mesh_path = None
        if self.pending_study is not None:
            self.pending_study.workspace.cleanup()
            self.pending_study = None
        if not ok and not inspecting:
            self._show_solve_failure()
        self._controls()
        (self.mesh_inspection_finished if inspecting else self.study_finished).emit(ok)

    def _dialog_destination(self, selection, extension, *, operation="export"):
        if not selection:
            return None
        if selection.lower().endswith(extension):
            return Path(selection)
        path = Path(selection + extension)
        try:
            exists = not path.is_symlink() and path.is_file()
        except OSError as error:
            if operation == "save":
                self._error(f"Could not save {path.name}: {error}")
            else:
                self._export_error(path, error)
            return None
        if exists:
            # The file picker confirmed the selected name, not one with an
            # extension appended by the application.
            buttons = QMessageBox.StandardButton
            choice = QMessageBox.question(
                self, "Replace project?" if operation == "save" else "Replace exported file?",
                f"<p>After adding {extension}, this {operation} would replace <b>{escape(path.name)}</b>. "
                "Replace that file?</p>",
                buttons.Yes | buttons.No, buttons.No,
            )
            if choice != buttons.Yes:
                return None
        return path

    def _export_error(self, path, error):
        self._error(f"Could not export {path.name}: {error}")

    def copy_study_summary(self):
        if not self.copy_summary_action.isEnabled():
            return
        project = self.editor.fields["project"].text().strip()
        study = self.editor.fields["study"].text().strip()
        summary = f"Project: {project}\nStudy: {study}\n{self.summary.text()}"
        if not self.result_notice.isHidden():
            summary += "\n" + self.result_notice.text()
        QApplication.clipboard().setText(summary)
        self.statusBar().showMessage("Copied study summary")

    def export_dialog(self):
        if not self.export_action.isEnabled():
            return
        path, _ = QFileDialog.getSaveFileName(self, "Export result", "temperature.vtk", "VTK result (*.vtk)")
        destination = self._dialog_destination(path, ".vtk")
        if destination is not None:
            self.export_to(destination)

    def export_slice_dialog(self):
        if not self.slice_export_action.isEnabled():
            return
        canvas = self.view.canvas
        project = self.editor.fields["project"].text().strip()[:40]
        study = self.editor.fields["study"].text().strip()[:40]
        axis = "xyz"[canvas.normal]
        filename = f"{project}-{study}-slice-{axis}{canvas.level:03d}.csv"
        path, _ = QFileDialog.getSaveFileName(
            self, "Export visible thermal slice", filename, "CSV table (*.csv)"
        )
        destination = self._dialog_destination(path, ".csv")
        if destination is not None:
            self.export_slice_to(destination)

    def export_slice_to(self, path):
        if not self.slice_export_action.isEnabled():
            return False
        canvas = self.view.canvas
        try:
            self._check_export_destination(path)
            with tempfile.TemporaryDirectory(prefix="slice-", dir=self.workspace.name) as staging:
                pending = Path(staging) / "slice.csv"
                with pending.open("w", encoding="ascii", newline="") as stream:
                    writer = csv.writer(stream, lineterminator="\n")
                    writer.writerow(("x_m", "y_m", "z_m", "temperature_K"))
                    writer.writerows(canvas.field.slice_samples(canvas.normal, canvas.level))
                self._atomic_export(pending, path)
        except (ValueError, OSError) as error:
            self._export_error(path, error)
            return False
        self.statusBar().showMessage("Exported visible temperature slice")
        return True

    def _check_export_destination(self, path):
        if not path.parent.is_dir():
            raise OSError("Destination folder is unavailable. Choose an existing, writable folder and try again.")
        if path.is_symlink() or (path.exists() and not path.is_file()):
            raise ValueError("Result destination must be a regular file.")
        for original in (self.path, self.study_project, self.vtk):
            if original and original.exists() and path.exists() and path.samefile(original):
                raise ValueError("Result destination is an input project or the accepted result.")

    @staticmethod
    def _atomic_export(source, path, *, expected=None):
        target = QSaveFile(str(path))
        if not target.open(QIODevice.OpenModeFlag.WriteOnly):
            raise OSError(target.errorString())
        try:
            digest = hashlib.sha256() if expected is not None else None
            transferred = 0
            with source.open("rb") as stream:
                while chunk := stream.read(65536):
                    if digest is not None:
                        transferred += len(chunk)
                        if transferred > expected["bytes"]:
                            raise ValueError("VTK differs from the accepted field.")
                        digest.update(chunk)
                    if target.write(chunk) != len(chunk):
                        raise OSError(target.errorString())
            if digest is not None and (transferred != expected["bytes"] or
                                      digest.hexdigest() != expected["sha256"]):
                raise ValueError("VTK differs from the accepted field.")
            if not target.commit():
                raise OSError(target.errorString())
        except BaseException:
            if target.isOpen():
                target.cancelWriting()
            raise

    def export_to(self, path):
        if not self.export_action.isEnabled():
            return False
        try:
            self._check_export_destination(path)
            self._atomic_export(self.vtk, path, expected=self.study_field_digest)
        except (ValueError, OSError) as error:
            self._export_error(path, error)
            return False
        self.statusBar().showMessage("Exported VTK result")
        return True

    def restore_bundle_dialog(self):
        if not self.restore_action.isEnabled():
            return
        archive, _ = QFileDialog.getOpenFileName(
            self, "Select stationary box study ZIP", "", "Toxal study bundle (*.zip)")
        if not archive:
            return
        selection, _ = QFileDialog.getSaveFileName(
            self, "Restore as a new project", str(Path(archive).with_suffix(".toxal")),
            "TOXAL projects (*.toxal)", options=QFileDialog.Option.DontConfirmOverwrite)
        if not selection:
            return
        target = Path(selection if selection.lower().endswith(".toxal") else selection + ".toxal")
        try:
            restore_project(archive, target)
        except (BadZipFile, CompressionError, OSError, RuntimeError, ValueError) as error:
            self._error(f"Could not restore {target.name}: {error}")
            return
        self.statusBar().showMessage(f"Restored project {target.name}. Use File → Open to edit it.")

    def export_bundle_dialog(self):
        if not self.bundle_action.isEnabled():
            return
        path, _ = QFileDialog.getSaveFileName(
            self, "Export study bundle", "study.zip", "Toxal study bundle (*.zip)"
        )
        destination = self._dialog_destination(path, ".zip")
        if destination is not None:
            self.export_bundle_to(destination)

    def export_bundle_to(self, path):
        if not self.bundle_action.isEnabled():
            return False
        try:
            self._check_export_destination(path)
            with tempfile.TemporaryDirectory(prefix="archive-", dir=self.workspace.name) as staging:
                archive = Path(staging) / "study.zip"
                write_study_bundle(
                    archive, self.study_project, self.vtk, self.study_output,
                    expected={"project.toxal": self.study_input_digest,
                              "solution.vtk": self.study_field_digest},
                )
                self._atomic_export(archive, path)
        except (ValueError, OSError) as error:
            self._export_error(path, error)
            return False
        self.statusBar().showMessage("Exported reproducible study bundle")
        return True

    def closeEvent(self, event):
        # Cancelling the unsaved-project dialog (or its Save as picker)
        # means the window stays open. Do not stop its running study.
        if not self._discard_or_save():
            event.ignore()
            return
        if self.job is not None:
            job = self.job
            self.cancel()
            job.waitForFinished(3000)
            if self.job is not None:
                event.ignore()
                return
        self._clear_result()
        self.workspace.cleanup()
        event.accept()


def configure_application(app):
    # Use a stable settings identity for installations under the current product name.
    app.setOrganizationName("TOXAL Multiphysics")
    app.setApplicationName("TOXAL Thermal")
    app.setApplicationDisplayName(DISPLAY_NAME)


def launch(project, runner):
    app = QApplication(sys.argv[:1])
    configure_application(app)
    window = Window(runner)
    window.show()
    if project:
        window.open_path(project)
    return app.exec()


def main():
    # Retain the older callable for existing launch scripts.
    from .__main__ import main as cli_main

    return cli_main()


if __name__ == "__main__":
    sys.exit(main())
