"""Toxal desktop front end for the versioned thermal solver process."""
import csv
from array import array
from concurrent.futures import Future, ThreadPoolExecutor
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
from threading import Event
from zipfile import BadZipFile
from zlib import error as CompressionError

from PySide6.QtCore import QIODevice, QProcess, QSaveFile, QSettings, Qt, QTimer, Signal, Slot
from PySide6.QtGui import QAction, QKeySequence
from PySide6.QtWidgets import (
    QApplication, QFileDialog, QFrame, QLabel, QMainWindow, QMessageBox, QPlainTextEdit,
    QProgressBar, QSplitter, QToolBar, QVBoxLayout, QWidget,
)

from . import DISPLAY_NAME
from .editor import ModelEditor, box_free_node_count
from .field import FieldView, NodalField, temperature_limits, temperature_readout
from .install_check import probe_runner
from .mesh_inspection import MeshInspection, _reals, _uint
from .mesh_study import MeshStudyDialog
from .process_capture import ProcessCapture, SOLVE_STDOUT_LIMIT
from .step_study import StepStudyDialog
from .study_bundle import restore_project, solver_fingerprint, write_study_bundle


# Match the native thermal project reader.
_PROJECT_LIMIT = 64 * 1024


_STRUCTURED_RESULT_KEYS = (
    "project", "study", "nodes", "tetrahedra", "iterations", "initial_residual", "residual",
    "min_K", "max_K", "generated_W", "neumann_out_W", "convection_out_W", "fixed_out_W",
    "balance_defect_W", "max_free_residual_W",
)


def _structured_result(payload):
    if len(payload) > SOLVE_STDOUT_LIMIT:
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


def _finite_box_product(*values):
    factors = [math.frexp(value) for value in values]
    return math.ldexp(math.prod(m for m, _ in factors), sum(e for _, e in factors))


def _verify_box_neumann_power(reported, lengths, fluxes):
    areas = {"x": lengths[1:], "y": lengths[::2], "z": lengths[:2]}
    try:
        powers = tuple(_finite_box_product(_reals(flux, 1)[0], *areas[side[0]])
                       for side, flux in fluxes)
    except OverflowError as error:
        raise ValueError("The staged prescribed flux power is out of range.") from error
    # Near cancellation, scale the tolerance with the largest physical face,
    # not with the signed net. Divide before summing to avoid overflow.
    scale = max(map(abs, powers), default=0.0)
    if not scale or abs(reported) / scale > len(powers) + 1e-9:
        matches = reported == 0.0 and scale == 0.0
    else:
        expected = math.fsum(power / scale for power in powers)
        matches = math.isclose(reported / scale, expected, rel_tol=1e-10,
                               abs_tol=1e-10 + 16 * (math.ulp(scale) / scale))
    if not matches:
        raise ValueError("Solver summary disagrees with the staged prescribed flux power.")
    return tuple((side, power) for (side, _), power in zip(fluxes, powers, strict=True))


def _verify_box_convection_power(reported, field, films, *, stop=None):
    """Integrate the verified P1 temperature against the staged film conditions."""
    # Keep exact double terms for scaled summation, without retaining one
    # Python float object per term or materializing the normalized weights.
    contributions = array("d")
    roundoff = array("d")
    face_spans = []

    def check_stop():
        if stop is not None and stop.is_set():
            raise InterruptedError("Box convection audit cancelled.")

    check_stop()
    rectangles = 0
    try:
        for side, film, ambient in films:
            h, ambient = _reals(f"{film} {ambient}", 2)
            start = len(contributions)
            if h == 0:
                face_spans.append((side, start, start))
                continue
            normal = "xyz".index(side[0])
            level = 0 if side.endswith("min") else len(field.axes[normal]) - 1
            u, v = [axis for axis in range(3) if axis != normal]
            a, b = field.axes[u], field.axes[v]
            index = [0, 0, 0]
            index[normal] = level
            for i in range(len(a) - 1):
                for j in range(len(b) - 1):
                    rectangles += 1
                    if stop is not None and rectangles % 256 == 0:
                        check_stop()
                    dx, dy = a[i + 1] - a[i], b[j + 1] - b[j]
                    # The verified native face splits each rectangle along
                    # its low-low to high-high diagonal. A linear triangle
                    # integrates to its area times the mean of its nodes.
                    for du, dv, weight in ((0, 0, 1 / 3), (1, 0, 1 / 6),
                                           (0, 1, 1 / 6), (1, 1, 1 / 3)):
                        index[u], index[v] = i + du, j + dv
                        node = field.value(index)
                        contributions.append(_finite_box_product(h, node - ambient, dx, dy, weight))
                        roundoff.append(_finite_box_product(h, max(node, ambient),
                                                           dx, dy, weight, 64 * math.ulp(1.0)))
            face_spans.append((side, start, len(contributions)))
    except OverflowError as error:
        raise ValueError("The staged convective power is out of range.") from error
    check_stop()
    scale = max(abs(reported), max(map(abs, contributions), default=0.0),
                max(roundoff, default=0.0))
    if not scale:
        return tuple((side, 0.0) for side, _, _ in face_spans)
    tolerance = (5e-10 * math.fsum(abs(term) / scale for term in contributions)
                 + math.fsum(term / scale for term in roundoff))
    signed_total = math.fsum(term / scale for term in contributions)
    check_stop()
    if abs(reported / scale - signed_total) > tolerance:
        raise ValueError("Solver summary disagrees with the box field's convective power.")
    # Reuse the verified terms in the worker. Hold no second copy of them.
    # A per-face overflow must not invalidate a representable signed total.
    terms = memoryview(contributions)
    result = []
    for side, start, end in face_spans:
        check_stop()
        face = terms[start:end]
        try:
            power = math.fsum(face)
        except OverflowError:
            peak = max(map(abs, face))
            power = math.fsum(term / peak for term in face) * peak
        result.append((side, power if math.isfinite(power) else None))
    check_stop()
    return tuple(result)


def _face_power_line(title, powers):
    if not powers:
        return ""
    entries = []
    for side, power in powers:
        value = ("out of numeric range" if power is None else
                 "0 W" if power == 0 else f"{power:+.8g} W")
        entries.append(f"{side[0].upper()} {side[1:]}: {value}")
    return title + ": " + " · ".join(entries) + "\n"


def _box_residual_warning(data, flux_faces, film_faces, basis):
    """Advisory after CG iterations; never treat this as an accuracy bound."""
    if data["iterations"] == 0:
        return ""
    # Do not hide substantial flows just because opposite faces cancel.
    physical = [data[key] for key in ("generated_W", "neumann_out_W",
                                      "convection_out_W", "fixed_out_W")]
    physical += [power for _, power in (*flux_faces, *film_faces) if power is not None]
    scale = max(map(abs, physical))
    if not scale:
        return ""
    issues = [
        f"{label} {abs(data[key]):.4g} W"
        for key, label in (("balance_defect_W", "global heat imbalance"),
                           ("max_free_residual_W", "maximum free-node residual"))
        if abs(data[key]) / scale > 0.01
    ]
    if not issues:
        return ""
    setting = "absolute and relative tolerances" if basis == "both" else f"{basis} tolerance"
    return ("Warning: the accepted CG result still has a large thermal residual. "
            + "; ".join(issues)
            + f" (above 1% of the largest reported heat power, {scale:.4g} W).\n"
            + f"Check the expected heat flows, lower the {setting} and re-solve.\n")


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
    relative_cutoff = relative * initial
    tolerance = max(absolute, relative_cutoff)
    if not math.isfinite(tolerance) or residual > tolerance:
        raise ValueError("Solver summary does not meet the staged convergence tolerance.")
    if data["iterations"] == 0 and residual != initial:
        raise ValueError("Solver summary reports a residual change over zero iterations.")
    if data["iterations"] > 0 and initial <= tolerance:
        raise ValueError("Solver summary iterated despite an already converged initial residual.")
    basis = ("absolute" if absolute > relative_cutoff else
             "relative" if relative_cutoff > absolute else "both")
    return tolerance, basis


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
    prescribed_fluxes: tuple[tuple[str, str], ...]
    convection_films: tuple[tuple[str, str, str], ...]
    solver_settings: tuple[str, str, str]
    source_density: str
    input_digest: dict
    runner_path: Path
    runner_sha256: str
    conductivity: tuple[tuple[float, float, float], ...]


@dataclass(frozen=True)
class AcceptedBoxProvenance:
    project: str
    study: str
    input_sha256: str
    field_sha256: str
    runner_sha256: str
    warning: bool

    def report_fields(self, state):
        """Label accepted byte identities; none is a signature or physical validation."""
        return {
            "Project": self.project,
            "Study": self.study,
            "Result status": state,
            "Accepted input SHA-256": self.input_sha256,
            "Accepted VTK SHA-256": self.field_sha256,
            "Accepted runner SHA-256": self.runner_sha256,
        }


@dataclass(frozen=True)
class PendingFieldValidation:
    future: Future
    stop: Event
    study: PendingBoxStudy
    summary_lines: list[str]
    summary: dict
    raw_summary: bytes


def _validate_box_field(pending, data, stop):
    """Validate the staged numerical result without touching Qt or live widgets."""
    cutoff = _verify_box_convergence(data, pending.solver_settings)
    divisions = tuple(map(int, pending.geometry[:3]))
    lengths = tuple(map(float, pending.geometry[3:]))
    if (data["nodes"] != math.prod(n + 1 for n in divisions)
            or data["tetrahedra"] != 6 * math.prod(divisions)):
        raise ValueError("Mesh counts disagree with the structured solver summary.")
    free = box_free_node_count(divisions, {side for side, _ in pending.fixed_temperatures})
    if free == 0 and any(data[key] != 0 for key in (
            "iterations", "initial_residual", "residual", "max_free_residual_W")):
        raise ValueError("Solver reports iteration or a free-equation residual with no free temperature unknowns.")
    source = _reals(pending.source_density, 1)[0]
    # Staged boxes have a uniform source. Compute its independent
    # volume integral without an overflowing intermediate product.
    try:
        generated = _finite_box_product(source, *lengths)
    except OverflowError as error:
        raise ValueError("The staged heat generation is out of range.") from error
    if not math.isclose(data["generated_W"], generated, rel_tol=1e-10,
                        abs_tol=16 * math.ulp(generated) if generated else 0.0):
        raise ValueError("Solver summary disagrees with the staged heat generation.")
    # Without Dirichlet nodes the native constraint reaction is
    # an empty sum, independent of the reported energy defect.
    if not pending.fixed_temperatures and data["fixed_out_W"] != 0.0:
        raise ValueError("Solver reports fixed-temperature heat flow with no prescribed-temperature boundary.")
    flux_faces = _verify_box_neumann_power(data["neumann_out_W"], lengths, pending.prescribed_fluxes)
    field = NodalField.read(pending.vtk, divisions, source_density=source, stop=stop,
                            conductivity=pending.conductivity,
                            staged_box=(lengths, pending.fixed_temperatures))
    film_faces = _verify_box_convection_power(data["convection_out_W"], field, pending.convection_films, stop=stop)
    # Both native writers serialize the same doubles at round-trip precision.
    if (min(field.values), max(field.values)) != (data["min_K"], data["max_K"]):
        raise ValueError("Temperature field disagrees with the structured solver summary.")
    return field, divisions, lengths, cutoff, free, flux_faces, film_faces


def _stage_flux_csv(vtk, dimensions, expected, pending, stop=None):
    with pending.open("w", encoding="ascii", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(("cell_id", "centroid_x_m", "centroid_y_m", "centroid_z_m",
                         "qx_W_m2", "qy_W_m2", "qz_W_m2"))
        parsed = NodalField.read(vtk, dimensions, cell_row=writer.writerow, stop=stop)
    if parsed.source_digest != expected:
        raise ValueError("VTK differs from the accepted field.")


@dataclass
class PendingFluxExport:
    stage: tempfile.TemporaryDirectory
    pending: Path
    target: Path
    target_stamp: tuple | None
    future: Future
    stop: Event


class Window(QMainWindow):
    study_finished = Signal(bool)
    flux_export_finished = Signal(bool)
    mesh_inspection_finished = Signal(bool)

    def __init__(self, runner=None):
        super().__init__()
        self.runner = find_runner(runner)
        self.workspace = tempfile.TemporaryDirectory(prefix="toxal-thermal-")
        self.study_workspace = None
        self.flux_job = None
        self.flux_poll = QTimer(self)
        self.flux_poll.setInterval(25)
        self.flux_poll.timeout.connect(self._poll_flux_export)
        self.field_validation = None
        self.field_poll = QTimer(self)
        self.field_poll.setInterval(25)
        self.field_poll.timeout.connect(self._poll_field_validation)
        self.pending_study = None
        self.study_project = None
        self.study_output = None
        self.study_input_digest = self.study_field_digest = self.study_runner_sha256 = None
        self.study_provenance = None
        self.vtk = None
        self.path = None
        self.project_fingerprint = None
        self.dirty = False
        self.loading = False
        self.job = None
        self.job_capture = None
        self.mesh_path = None
        self.cancelled = False
        self.editor = ModelEditor()
        self.view = FieldView()
        self.summary = QLabel()
        self.summary.setWordWrap(True)
        # A persistent result-state and identity strip is visible beside the
        # field rather than relying on the transient status bar or export ZIP.
        self.result_context = QFrame()
        self.result_context.setFrameShape(QFrame.Shape.StyledPanel)
        self.result_context.setFrameShadow(QFrame.Shadow.Plain)
        context_layout = QVBoxLayout(self.result_context)
        context_layout.setContentsMargins(8, 5, 8, 5)
        context_layout.setSpacing(2)
        self.result_state = QLabel()
        self.result_state.setTextFormat(Qt.TextFormat.PlainText)
        self.result_state.setWordWrap(True)
        state_font = self.result_state.font()
        state_font.setBold(True)
        self.result_state.setFont(state_font)
        self.result_state.setAccessibleName("Thermal result status")
        self.result_identity = QLabel()
        self.result_identity.setTextFormat(Qt.TextFormat.PlainText)
        self.result_identity.setWordWrap(True)
        self.result_identity.setAccessibleName("Accepted thermal result provenance")
        selectable = (Qt.TextInteractionFlag.TextSelectableByMouse |
                      Qt.TextInteractionFlag.TextSelectableByKeyboard)
        self.result_state.setTextInteractionFlags(selectable)
        self.result_identity.setTextInteractionFlags(selectable)
        context_layout.addWidget(self.result_state)
        context_layout.addWidget(self.result_identity)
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
        layout.addWidget(self.result_context)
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
        self.reload_action = action(files, "Reload project from disk…", self.reload_project)
        self.save_action = action(files, "Save", self.save, QKeySequence.StandardKey.Save, True)
        self.save_as_action = action(files, "Save as…", self.save_as, QKeySequence.StandardKey.SaveAs)
        self.export_action = action(files, "Export result VTK…", self.export_dialog)
        self.slice_export_action = action(files, "Export visible slice CSV…", self.export_slice_dialog)
        self.slice_image_action = action(files, "Export temperature slice PNG…", self.export_slice_image_dialog)
        self.probe_export_action = action(files, "Export probe line CSV…", self.export_probe_dialog)
        self.view.canvas.probe_available.connect(self._probe_export_controls)
        self.flux_export_action = action(files, "Export box heat flux CSV…", self.export_flux_dialog)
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
        study.addSeparator()
        self.find_coldest_action = action(study, "Find coldest box node",
                                          lambda: self.view.probe_extremum(hottest=False))
        self.find_hottest_action = action(study, "Find hottest box node",
                                          lambda: self.view.probe_extremum(hottest=True))
        self.editor.changed.connect(self._edited)
        self._controls()
        self.statusBar().showMessage("Ready" if self.runner else "Choose the installed toxal-run under Study → Locate solver.")

    def _controls(self):
        idle = self.job is None
        self.editor.setEnabled(idle)
        for action in (self.new_action, self.open_action, self.save_action, self.save_as_action,
                       self.restore_action, self.run_action, self.runner_action, self.mesh_action, self.mesh_solve_action, self.step_action):
            action.setEnabled(idle)
        self.reload_action.setEnabled(idle and self.flux_job is None and self.path is not None)
        self.cancel_action.setEnabled(not idle and not self.cancelled)
        self.cancel_action.setText("Cancel inspection" if self.mesh_path else "Cancel solve")
        has_result = idle and self.view.canvas.field is not None and self.study_output is not None
        self.export_action.setEnabled(has_result)
        self.slice_export_action.setEnabled(has_result)
        self.slice_image_action.setEnabled(has_result)
        self._probe_export_controls()
        self.flux_export_action.setEnabled(has_result and self.flux_job is None)
        self.run_action.setEnabled(idle and self.flux_job is None)
        self.bundle_action.setEnabled(has_result)
        self.copy_summary_action.setEnabled(has_result)
        self.find_coldest_action.setEnabled(has_result)
        self.find_hottest_action.setEnabled(has_result)
        self.activity.setVisible(not idle)
        name = self.path.name if self.path else "Untitled"
        self.setWindowTitle(f"{name}{' *' if self.dirty else ''} — {DISPLAY_NAME}")
        self._refresh_result_context()

    def _accepted_result_state(self):
        current = self.study_provenance
        if current is None:
            return ("Solving — awaiting accepted result" if self.pending_study is not None
                    else "No accepted thermal result — Solve (F5)")
        if self.pending_study is not None:
            state = "Previous accepted result — new solve in progress"
        elif not self.result_notice.isHidden():
            state = "Previous accepted result — latest solve did not complete"
        else:
            state = "Accepted result"
        return state + (" — see numerical warning" if current.warning else "")

    def _refresh_result_context(self):
        state = self._accepted_result_state()
        self.result_state.setText(state)
        self.result_state.setAccessibleDescription(state)
        provenance = self.study_provenance
        self.result_identity.setVisible(provenance is not None)
        if provenance is None:
            self.result_identity.clear()
            self.result_identity.setToolTip("")
            self.result_identity.setAccessibleDescription("")
            return
        self.result_identity.setText(
            f"{provenance.project} / {provenance.study}  ·  "
            f"Input {provenance.input_sha256[:12]}  ·  "
            f"VTK {provenance.field_sha256[:12]}  ·  "
            f"Runner {provenance.runner_sha256[:12]}"
        )
        full = "\n".join(f"{key}: {value}" for key, value in
                         provenance.report_fields(state).items())
        # These are the bytes accepted at solve completion. They do not
        # identify a newly selected runner or assert authenticity.
        full += "\nUse Copy study summary for full byte identifiers."
        self.result_identity.setToolTip(full)
        self.result_identity.setAccessibleDescription(full)

    @Slot(bool)
    def _probe_export_controls(self, _available=False):
        self.probe_export_action.setEnabled(
            self.slice_export_action.isEnabled() and self.view.canvas.selected is not None)

    def _clear_result(self, *, remember_comparison=False):
        cancelled_flux = self._cancel_flux_export()
        self.view.set_field(None, remember_comparison=remember_comparison)
        self.summary.clear()
        self.result_notice.hide()
        self.study_project = self.vtk = self.study_output = None
        self.study_input_digest = self.study_field_digest = self.study_runner_sha256 = None
        self.study_provenance = None
        self._refresh_result_context()
        if self.study_workspace is not None:
            self.study_workspace.cleanup()
            self.study_workspace = None
        if cancelled_flux:
            self.flux_export_finished.emit(False)

    def _clear_mesh_inspection(self):
        self.mesh_details.clear()
        self.mesh_details.hide()

    def _edited(self):
        if not self.loading:
            self.dirty = True
            self._clear_result(remember_comparison=True)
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
        self.view.reset_reference_scale()
        self._clear_mesh_inspection()
        self.console.clear()
        self._controls()
        self.statusBar().showMessage("New thermal project")

    def open_dialog(self):
        path, _ = QFileDialog.getOpenFileName(self, "Open thermal project", "", "TOXAL projects (*.toxal);;Legacy projects (*." + bytes.fromhex("6e6f7661").decode("ascii") + ")")
        if path and self._discard_or_save():
            self.open_path(Path(path))

    def reload_project(self):
        """Read the current saved path without writing it or another copy."""
        if not self.reload_action.isEnabled():
            return False
        path = self.path
        if self.dirty:
            buttons = QMessageBox.StandardButton
            choice = QMessageBox.question(
                self, "Reload project from disk",
                "Discard unsaved edits and read the project from disk?",
                buttons.Discard | buttons.Cancel, buttons.Cancel)
            if choice != buttons.Discard or self.path != path or not self.reload_action.isEnabled():
                return False
        else:
            try:
                if self._project_fingerprint(path) == self.project_fingerprint:
                    self.statusBar().showMessage("Project is unchanged on disk")
                    return True
            except (OSError, ValueError) as error:
                self._error(error)
                return False
        # open_path validates a private snapshot and changes the editor only
        # on success. A failed read must not discard the edits just confirmed.
        return self.open_path(path)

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
        self.view.reset_reference_scale()
        self._clear_mesh_inspection()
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
            if path.suffix.lower() != ".toxal":
                raise ValueError("Save destination requires .toxal.")
            initial_stamp = self._file_stamp(path)
            if initial_stamp is not None and not stat.S_ISREG(initial_stamp[2]):
                raise ValueError("Project destination must be a regular file.")
            same_project = self.path is not None and path.resolve() == self.path.resolve()
            if same_project:
                try:
                    current = self._project_fingerprint(path)
                except (FileNotFoundError, ValueError):
                    current = None
                if current is None or current != self.project_fingerprint:
                    raise ValueError("Project file changed or was removed on disk. "
                                     "Use Save as to keep your edits in a new file.")
            def recheck_destination():
                if self._file_stamp(path) != initial_stamp:
                    raise ValueError("Project destination changed while saving. "
                                     "Use Save as to keep your edits in a new file.")

            # Let the native writer canonicalize privately. The user's target is
            # not opened for replacement until the staged project is complete.
            # The final metadata check is best effort, not an interprocess lock.
            with tempfile.TemporaryDirectory(prefix="save-", dir=self.workspace.name) as work:
                snapshot = Path(work) / "input.toxal"
                canonical = Path(work) / "project.toxal"
                snapshot.write_text(self.editor.text(focus_error=True), encoding="ascii")
                self._invoke("save-as", snapshot, canonical)
                fingerprint = self._project_fingerprint(canonical)
                self._atomic_export(canonical, path, before_commit=recheck_destination)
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
        if self.flux_job is not None:
            return
        if self.job is not None or not self._runner_ready():
            return
        self.console.clear()
        workspace = None
        try:
            serialized = self.editor.text(focus_error=True).encode("ascii")
            runner_path = Path(self.runner).resolve(strict=True)
            runner_sha256 = solver_fingerprint(runner_path)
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
            prescribed_fluxes = tuple(
                (side, value.text().strip())
                for side, (condition, value, _) in self.editor.sides.items()
                if condition.currentData() == "outward_flux"
            )
            convection_films = tuple(
                (side, coefficient.text().strip(), ambient.text().strip())
                for side, (condition, coefficient, ambient) in self.editor.sides.items()
                if condition.currentData() == "convection"
            )
            solver_settings = tuple(self.editor.fields[key].text().strip()
                                    for key in ("iterations", "relative", "absolute"))
            # Use the exact accepted material row of the staged project,
            # not live editor controls when the asynchronous result arrives.
            _, _, material_kind, *components = serialized.splitlines()[4].decode("ascii").split()
            if material_kind == "isotropic":
                xx, = map(float, components)
                yy = zz = xx
                xy = xz = yz = 0.
            else:
                xx, yy, zz, xy, xz, yz = map(float, components)
            conductivity = ((xx, xy, xz), (xy, yy, yz), (xz, yz, zz))
            self.pending_study = PendingBoxStudy(
                workspace, project, vtk, geometry, fixed_temperatures, prescribed_fluxes,
                convection_films, solver_settings,
                self.editor.fields["source"].text().strip(), digest, runner_path, runner_sha256, conductivity)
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
        self._clear_mesh_inspection()
        self.mesh_path = path
        self._start_job(["inspect-mesh", str(path)], "Inspecting Gmsh mesh…")

    def _start_job(self, arguments, status):
        self.cancelled = False
        job = QProcess(self)
        self.job = job
        self.job_capture = ProcessCapture(inspection=self.mesh_path is not None)
        job.setProgram(str(self.pending_study.runner_path) if self.pending_study else self.runner)
        job.setArguments(arguments)
        # Capture both streams as Qt drains the child pipes, not after an
        # unbounded run. Associate callbacks with their owning invocation.
        job.readyReadStandardOutput.connect(lambda: self._capture_job_output(job, "stdout"))
        job.readyReadStandardError.connect(lambda: self._capture_job_output(job, "stderr"))
        job.finished.connect(lambda code, status: self._finished(code, status, job))
        job.errorOccurred.connect(lambda error: self._process_error(error, job))
        self._controls()
        self.statusBar().showMessage(status)
        job.start()

    def cancel(self):
        if self.job is not None:
            self.cancelled = True
            self._controls()
            self.statusBar().showMessage("Cancelling inspection…" if self.mesh_path else "Cancelling solve…")
            if self.field_validation is not None:
                self.field_validation.stop.set()
            else:
                self.job.kill()

    def _capture_job_output(self, job, stream):
        capture = self.job_capture
        if job is not self.job or capture is None:
            return
        chunk = (job.readAllStandardOutput() if stream == "stdout"
                 else job.readAllStandardError())
        if self.cancelled:
            return
        if not capture.append(stream, chunk) and job.state() != QProcess.ProcessState.NotRunning:
            job.kill()

    def _process_error(self, error, job):
        if error == QProcess.ProcessError.FailedToStart and job is self.job:
            self._error(job.errorString())
            self._release_job(False)

    def _finished(self, code, exit_status, job):
        if job is not self.job:
            return
        # A final read is necessary even if readyRead was not delivered before
        # finished (e.g. a short process writes just before exiting).
        self._capture_job_output(job, "stdout")
        self._capture_job_output(job, "stderr")
        capture = self.job_capture
        ok = False
        try:
            if self.cancelled:
                self.statusBar().showMessage("Inspection cancelled" if self.mesh_path else "Solve cancelled")
            elif capture.failure is not None:
                raise ValueError(capture.failure)
            elif code != 0 or exit_status != QProcess.ExitStatus.NormalExit:
                diagnostic = capture.payload("stderr").decode("utf-8", "replace").strip()
                raise ValueError(diagnostic or f"Solver exited with code {code}.")
            elif self.mesh_path is not None:
                metadata = MeshInspection.read(capture.payload("stdout"))
                self.mesh_details.setPlainText(metadata.describe(self.mesh_path.name))
                self.mesh_details.show()
                self.statusBar().showMessage("Mesh inspection complete")
                ok = True
            else:
                accepted_output = capture.payload("stdout")
                output, data = _structured_result(accepted_output)
                if (data["project"] != self.editor.fields["project"].text().strip() or
                        data["study"] != self.editor.fields["study"].text().strip()):
                    raise ValueError("Result belongs to a different project or study.")
                pending = self.pending_study
                if pending is None:
                    raise ValueError("The staged structured study is no longer active.")
                if solver_fingerprint(pending.runner_path) != pending.runner_sha256:
                    raise ValueError("Solver executable changed during the study; solve again.")
                # A result may only replace the one associated with the same current input.
                self._verify_live_study_input(pending)
                stop = Event()
                executor = ThreadPoolExecutor(max_workers=1, thread_name_prefix="toxal-field")
                try:
                    future = executor.submit(_validate_box_field, pending, data, stop)
                finally:
                    executor.shutdown(wait=False)
                self.field_validation = PendingFieldValidation(
                    future, stop, pending, output, data, accepted_output)
                self.statusBar().showMessage("Checking solver result…")
                self.field_poll.start()
                return
        except (OSError, ValueError, KeyError, IndexError, RuntimeError) as error:
            self._error(error)
        self._release_job(ok)

    def _verify_live_study_input(self, pending):
        current = hashlib.sha256(self.editor.text().encode("ascii")).hexdigest()
        with pending.project.open("rb") as source:
            staged = hashlib.sha256(source.read(pending.input_digest["bytes"] + 1)).hexdigest()
        if current != pending.input_digest["sha256"] or staged != current:
            raise ValueError("The structured study input changed while solving.")

    def _poll_field_validation(self):
        validation = self.field_validation
        if validation is None or not validation.future.done():
            return
        self.field_validation = None
        self.field_poll.stop()
        ok = False
        try:
            if self.cancelled:
                self.statusBar().showMessage("Solve cancelled")
            else:
                field, divisions, lengths, cutoff, free, flux_faces, film_faces = validation.future.result()
                self._verify_live_study_input(validation.study)
                self._adopt_box_field(field, validation.study, divisions, lengths,
                                      validation.summary_lines, validation.summary, validation.raw_summary,
                                      cutoff, free, flux_faces, film_faces)
                ok = True
        except (OSError, ValueError, KeyError, IndexError, RuntimeError) as error:
            self._error(error)
        self._release_job(ok)

    def _adopt_box_field(self, field, pending, divisions, lengths, output, data, accepted_output,
                         cutoff, free, flux_faces, film_faces):
        size_label = " × ".join(f"{length:.12g}" for length in lengths)
        grid_label = " × ".join(map(str, divisions))
        cold, hot = temperature_limits(data["min_K"], data["max_K"], digits=8)
        volume_mean = temperature_readout(field.volume_average_kelvin, data["min_K"], data["max_K"], digits=12)
        tolerance, basis = cutoff
        equations = (
            f"Maximum reassembled free-node residual {data['max_free_residual_W']!r} W"
            if free else "All mesh temperatures are prescribed; no free equations were solved."
        )
        summary = (
            f"Box size (X × Y × Z): {size_label} m\n"
            f"Grid divisions (X × Y × Z): {grid_label}\n"
            f"{data['nodes']} nodes · {data['tetrahedra']} tetrahedra · {data['iterations']} CG iterations\n"
            f"{free} free temperature unknowns · {data['nodes'] - free} prescribed nodes\n"
            f"CG residual: {data['initial_residual']!r} → {data['residual']!r} W · "
            f"cutoff {tolerance!r} W ({basis})\n"
            f"{equations}\n"
            f"Temperature {cold} – {hot} K\n"
            f"Volume-average temperature {volume_mean} K\n"
            f"Generated heat {data['generated_W']:.8g} W · "
            f"Heat balance defect {data['balance_defect_W']:.4g} W\n"
            f"Prescribed outward flux power {data['neumann_out_W']:.8g} W · "
            f"Convective power {data['convection_out_W']:.8g} W · "
            f"Fixed-temperature power {data['fixed_out_W']:.8g} W\n"
            f"{_face_power_line('Prescribed flux by face', flux_faces)}"
            f"{_face_power_line('Convection by face', film_faces)}"
            "Outward power is positive; negative surface power enters the box."
        )
        # A loose absolute tolerance can accept the starting guess even with
        # a nonzero load. Do not flag an exactly zero initial residual.
        initial = data["initial_residual"]
        if data["iterations"] == 0 and initial > 0:
            summary = (
                "Warning: CG stopped before iterating with a nonzero initial residual "
                f"({initial:.4g} W). The result may miss temperature gradients or heat flow. "
                "Check the heat-flow scale; lower the absolute tolerance and re-solve.\n"
                + summary
            )
        residual_warning = _box_residual_warning(data, flux_faces, film_faces, basis)
        summary = residual_warning + summary
        # Adopt the new workspace only after its response and field agree.
        if self.study_workspace is not None:
            self.study_workspace.cleanup()
        self.study_workspace = pending.workspace
        self.study_project = pending.project
        self.vtk = pending.vtk
        self.study_input_digest = pending.input_digest
        self.study_runner_sha256 = pending.runner_sha256
        self.pending_study = None
        self.view.set_field(field)
        self.study_output = accepted_output
        self.study_field_digest = field.source_digest
        self.study_provenance = AcceptedBoxProvenance(
            data["project"], data["study"], pending.input_digest["sha256"],
            field.source_digest["sha256"], pending.runner_sha256,
            bool(residual_warning or (data["iterations"] == 0 and initial > 0)),
        )
        self.summary.setText(summary)
        self.result_notice.hide()
        self.console.setPlainText("\n".join(output))
        self.statusBar().showMessage(
            "Study complete with thermal residual warning" if residual_warning else "Study complete")

    def _release_job(self, ok):
        self.job.deleteLater()
        self.job = None
        self.job_capture = None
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
            stamp = self._file_stamp(path)
            if stamp is not None and stat.S_ISREG(stamp[2]):
                # The picker confirmed the selected name, not one with an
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
                # Approval was for the file present before the modal dialog,
                # not a replacement, edit, or deletion while it was open.
                if self._file_stamp(path) != stamp:
                    raise ValueError("Destination changed during confirmation. Choose it again.")
        except (OSError, ValueError) as error:
            if operation == "save":
                self._error(f"Could not save {path.name}: {error}")
            else:
                self._export_error(path, error)
            return None
        return path

    def _export_error(self, path, error):
        self._error(f"Could not export {path.name}: {error}")

    def copy_study_summary(self):
        if not self.copy_summary_action.isEnabled():
            return
        provenance = self.study_provenance
        if provenance is None:
            return
        report = provenance.report_fields(self._accepted_result_state())
        summary = "\n".join(f"{key}: {value}" for key, value in report.items())
        summary += "\n" + self.summary.text()
        if not self.result_notice.isHidden():
            summary += "\n" + self.result_notice.text()
        QApplication.clipboard().setText(summary)
        self.statusBar().showMessage("Copied study summary")

    def _study_export_filename(self, suffix):
        project, study = (self.editor.fields[key].text().strip() for key in ("project", "study"))
        stem = f"{project[:40]}-{study[:40]}"
        # A hyphenated study makes the project/study boundary ambiguous.
        # Shortening and case-insensitive filesystems can also make distinct
        # IDs look the same. Keep simple names and disambiguate only those cases.
        if ("-" in study or max(len(project), len(study)) > 40
                or project != project.lower() or study != study.lower()):
            identity = f"{project}\0{study}".encode("ascii")
            # Native IDs cannot contain ~, so these names cannot overlap
            # the ordinary untagged basename format.
            stem += "~" + hashlib.sha256(identity).hexdigest()[:16]
        return f"{stem}-{suffix}"

    def _box_export_destination(self, action, title, filename, file_filter, extension, *, slice_selection=None):
        canvas = self.view.canvas
        field = canvas.field
        path, _ = QFileDialog.getSaveFileName(self, title, filename, file_filter)
        destination = self._dialog_destination(path, extension)
        if destination is None:
            return None
        # File picking and appended-extension confirmation may process events.
        # Do not substitute data from another accepted solve or visible slice.
        if not action.isEnabled() or canvas.field is not field:
            self._export_error(destination, "Solved field changed while choosing a filename; export again.")
            return None
        if slice_selection is not None and (canvas.normal, canvas.level) != slice_selection:
            self._export_error(destination, "Selected slice changed while choosing a filename; export again.")
            return None
        return destination

    def export_dialog(self):
        if not self.export_action.isEnabled():
            return
        destination = self._box_export_destination(
            self.export_action, "Export result", self._study_export_filename("temperature.vtk"),
            "VTK result (*.vtk)", ".vtk")
        if destination is not None:
            self.export_to(destination)

    def export_slice_dialog(self):
        if not self.slice_export_action.isEnabled():
            return
        canvas = self.view.canvas
        axis = "xyz"[canvas.normal]
        filename = self._study_export_filename(f"slice-{axis}{canvas.level:03d}.csv")
        destination = self._box_export_destination(
            self.slice_export_action, "Export visible thermal slice", filename,
            "CSV table (*.csv)", ".csv", slice_selection=(canvas.normal, canvas.level))
        if destination is not None:
            self.export_slice_to(destination)

    def export_slice_to(self, path):
        if not self.slice_export_action.isEnabled():
            return False
        canvas = self.view.canvas
        return self._export_nodal_csv(path, canvas.field.slice_samples(canvas.normal, canvas.level),
                                      "Exported visible temperature slice")

    def export_slice_image_dialog(self):
        if not self.slice_image_action.isEnabled():
            return
        canvas = self.view.canvas
        axis = "xyz"[canvas.normal]
        appearance = (canvas.fill_plot, canvas.reference_scale)
        result_state = self._accepted_result_state()
        filename = self._study_export_filename(f"slice-{axis}{canvas.level:03d}.png")
        destination = self._box_export_destination(
            self.slice_image_action, "Export temperature slice image", filename,
            "PNG image (*.png)", ".png", slice_selection=(canvas.normal, canvas.level))
        if destination is None:
            return
        if (canvas.fill_plot, canvas.reference_scale) != appearance:
            self._export_error(destination, "Plot scale changed while choosing a filename; export again.")
            return
        if self._accepted_result_state() != result_state:
            self._export_error(destination, "Result status changed while choosing a filename; export again.")
            return
        self.export_slice_image_to(destination)

    def export_slice_image_to(self, path):
        if not self.slice_image_action.isEnabled():
            return False
        try:
            self._check_export_destination(path)
            stamp = self._file_stamp(path)
            with tempfile.TemporaryDirectory(prefix="figure-", dir=self.workspace.name) as staging:
                pending = Path(staging) / "slice.png"
                provenance = self.study_provenance
                if provenance is None:
                    raise ValueError("No accepted result provenance for the temperature slice.")
                report = provenance.report_fields(self._accepted_result_state())
                caption = (f"{report['Result status']}  |  Input {provenance.input_sha256[:12]}"
                           f"  |  {provenance.project} / {provenance.study}")
                image = self.view.canvas.report_image(provenance=report, caption=caption)
                if not image.save(str(pending), "PNG"):
                    raise OSError("Could not encode the temperature slice as PNG.")
                self._publish_checked_export(pending, path, stamp)
        except (ValueError, OSError) as error:
            self._export_error(path, error)
            return False
        self.statusBar().showMessage("Exported temperature slice PNG")
        return True

    def export_probe_dialog(self):
        if not self.probe_export_action.isEnabled():
            return
        canvas = self.view.canvas
        field, axis, selected = canvas.field, canvas.normal, canvas.selected
        i, j = selected
        filename = self._study_export_filename(f"probe-{'xyz'[axis]}-u{i:03d}-v{j:03d}.csv")
        path, _ = QFileDialog.getSaveFileName(
            self, "Export temperature probe line", filename, "CSV table (*.csv)"
        )
        destination = self._dialog_destination(path, ".csv")
        if destination is None:
            return
        if (not self.probe_export_action.isEnabled() or canvas.field is not field
                or canvas.normal != axis or canvas.selected != selected):
            self._export_error(destination, "Probe or solved field changed; select a node and try again.")
            return
        self.export_probe_to(destination)

    def export_probe_to(self, path):
        if not self.probe_export_action.isEnabled():
            return False
        canvas = self.view.canvas
        return self._export_nodal_csv(path, canvas.field.line_samples(canvas.normal, *canvas.selected),
                                      "Exported temperature probe line")

    def _export_nodal_csv(self, path, rows, message):
        try:
            self._check_export_destination(path)
            stamp = self._file_stamp(path)
            with tempfile.TemporaryDirectory(prefix="nodal-", dir=self.workspace.name) as staging:
                pending = Path(staging) / "nodes.csv"
                with pending.open("w", encoding="ascii", newline="") as stream:
                    writer = csv.writer(stream, lineterminator="\n")
                    writer.writerow(("x_m", "y_m", "z_m", "temperature_K"))
                    writer.writerows(rows)
                self._publish_checked_export(pending, path, stamp)
        except (ValueError, OSError) as error:
            self._export_error(path, error)
            return False
        self.statusBar().showMessage(message)
        return True

    def export_flux_dialog(self):
        if not self.flux_export_action.isEnabled():
            return
        destination = self._box_export_destination(
            self.flux_export_action, "Export box cell heat flux",
            self._study_export_filename("cell-heat-flux.csv"), "CSV table (*.csv)", ".csv")
        if destination is not None:
            self._start_flux_export(destination)

    def _flux_dimensions(self):
        return tuple(len(axis) - 1 for axis in self.view.canvas.field.axes)

    @staticmethod
    def _file_stamp(path):
        try:
            info = path.lstat()
        except FileNotFoundError:
            return None
        return info.st_dev, info.st_ino, info.st_mode, info.st_size, info.st_mtime_ns, info.st_ctime_ns

    def _start_flux_export(self, path):
        stage = None
        try:
            self._check_export_destination(path)
            stamp = self._file_stamp(path)
            stage = tempfile.TemporaryDirectory(prefix="flux-csv-", dir=self.workspace.name)
            pending = Path(stage.name) / "cell-heat-flux.csv"
            stop = Event()
            executor = ThreadPoolExecutor(max_workers=1, thread_name_prefix="toxal-flux")
            try:
                future = executor.submit(_stage_flux_csv, self.vtk, self._flux_dimensions(),
                                         self.study_field_digest.copy(), pending, stop)
            finally:
                executor.shutdown(wait=False)
            self.flux_job = PendingFluxExport(stage, pending, path, stamp, future, stop)
        except (OSError, ValueError, RuntimeError) as error:
            if stage is not None:
                stage.cleanup()
            self._export_error(path, error)
            self.flux_export_finished.emit(False)
            return
        self.flux_poll.start()
        self._controls()
        self.statusBar().showMessage("Preparing box heat flux export…")

    def _take_flux_job(self):
        job, self.flux_job = self.flux_job, None
        self.flux_poll.stop()
        return job

    def _cancel_flux_export(self):
        if self.flux_job is None:
            return False
        job = self._take_flux_job()
        job.stop.set()
        # The parser checks between bounded reads. Release the VTK file
        # before cleaning up its workspace (including on Windows).
        try:
            job.future.result()
        except Exception:
            pass
        finally:
            job.stage.cleanup()
        return True

    def _poll_flux_export(self):
        if self.flux_job is None or not self.flux_job.future.done():
            return
        job = self._take_flux_job()
        ok = False
        try:
            job.future.result()
            self._publish_checked_export(job.pending, job.target, job.target_stamp)
            self.statusBar().showMessage("Exported box cell heat flux")
            ok = True
        except Exception as error:
            self._export_error(job.target, error)
        finally:
            job.stage.cleanup()
            self._controls()
            self.flux_export_finished.emit(ok)

    def export_flux_to(self, path):
        """Synchronous internal entry point; the File-menu action runs off-thread."""
        if not self.flux_export_action.isEnabled():
            return False
        try:
            self._check_export_destination(path)
            stamp = self._file_stamp(path)
            with tempfile.TemporaryDirectory(prefix="flux-csv-", dir=self.workspace.name) as staging:
                pending = Path(staging) / "cell-heat-flux.csv"
                _stage_flux_csv(self.vtk, self._flux_dimensions(), self.study_field_digest, pending)
                self._publish_checked_export(pending, path, stamp)
        except (OSError, ValueError, OverflowError) as error:
            self._export_error(path, error)
            return False
        self.statusBar().showMessage("Exported box cell heat flux")
        return True

    def _check_export_destination(self, path):
        if not path.parent.is_dir():
            raise OSError("Destination folder is unavailable. Choose an existing, writable folder and try again.")
        if path.is_symlink() or (path.exists() and not path.is_file()):
            raise ValueError("Result destination must be a regular file.")
        for original in (self.path, self.study_project, self.vtk):
            if original and original.exists() and path.exists() and path.samefile(original):
                raise ValueError("Result destination is an input project or the accepted result.")

    def _publish_checked_export(self, source, path, stamp, *, expected=None):
        def unchanged():
            # Best effort: QSaveFile commits atomically, but the filesystem
            # does not offer a compare-and-replace primitive here.
            if self._file_stamp(path) != stamp:
                raise ValueError("Destination changed while the export was running; choose it again.")
            self._check_export_destination(path)

        unchanged()
        self._atomic_export(source, path, expected=expected, before_commit=unchanged)

    @staticmethod
    def _atomic_export(source, path, *, expected=None, before_commit=None):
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
            if before_commit is not None:
                before_commit()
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
            stamp = self._file_stamp(path)
            self._publish_checked_export(self.vtk, path, stamp, expected=self.study_field_digest)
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
        destination = self._box_export_destination(
            self.bundle_action, "Export study bundle", self._study_export_filename("study.zip"),
            "Toxal study bundle (*.zip)", ".zip")
        if destination is not None:
            self.export_bundle_to(destination)

    def export_bundle_to(self, path):
        if not self.bundle_action.isEnabled():
            return False
        try:
            self._check_export_destination(path)
            stamp = self._file_stamp(path)
            with tempfile.TemporaryDirectory(prefix="archive-", dir=self.workspace.name) as staging:
                archive = Path(staging) / "study.zip"
                write_study_bundle(
                    archive, self.study_project, self.vtk, self.study_output,
                    expected={"project.toxal": self.study_input_digest,
                              "solution.vtk": self.study_field_digest},
                    runner_sha256=self.study_runner_sha256,
                )
                self._publish_checked_export(archive, path, stamp)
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
            if self.field_validation is not None:
                try:
                    self.field_validation.future.result(timeout=3)
                except Exception:
                    pass
                self._poll_field_validation()
            else:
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
