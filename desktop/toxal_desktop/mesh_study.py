"""An isolated desktop study for a tagged Gmsh mesh and steady heat."""

import hashlib
from pathlib import Path
import tempfile

from PySide6.QtCore import QProcess, Qt, Signal
from PySide6.QtWidgets import (
    QComboBox, QDialog, QFileDialog, QFormLayout, QLabel, QLineEdit, QPushButton, QSpinBox,
)

from .mesh_bundle import MeshSettings, field_digest, write_mesh_bundle
from .mesh_result import MeshField, MeshSummary


class _SurfaceSelector(QComboBox):
    """Present validated surfaces but send only their numeric IDs to the solver."""

    def __init__(self, groups, surface_bounds):
        super().__init__()
        self.addItem("Choose a surface…", "")
        for group in groups:
            name = f" · {group.name}" if group.name else ""
            self.addItem(f"{group.tag}{name} · {group.count} triangles", str(group.tag))
            if group.tag in surface_bounds:
                self.setItemData(self.count() - 1, surface_bounds[group.tag], Qt.ItemDataRole.ToolTipRole)

    def text(self):
        return self.currentData()


class MeshStudyDialog(QDialog):
    finished_study = Signal(bool)
    INPUT_LIMIT = 16 * 1024 * 1024

    def __init__(self, parent, runner, source, atomic_export, *, inspected_groups=None, surface_bounds=None):
        super().__init__(parent)
        self.runner = runner
        self.source = Path(source)
        self.atomic_export = atomic_export
        self.setWindowTitle("Solve steady heat on imported Gmsh mesh")
        self.setMinimumWidth(530)
        self.workspace = tempfile.TemporaryDirectory(prefix="toxal-imported-study-")
        self.input = Path(self.workspace.name) / "input.msh"
        self.vtk = Path(self.workspace.name) / "solution.vtk"
        self.job = None
        self.field = None
        self.summary = None
        self.cancelled = False
        self.accepted_output = None

        layout = QFormLayout(self)
        description = QLabel("Mesh: " + self.source.name + "\n"
                             "Use coordinates in metres and positive exterior surface tags. "
                             "All other surfaces are insulated. One homogeneous material; no heat source.")
        description.setTextFormat(Qt.TextFormat.PlainText)
        description.setWordWrap(True)
        layout.addRow(description)
        self.k, self.t_a, self.t_b = (QLineEdit() for _ in range(3))
        if inspected_groups is None:
            self.tag_a, self.tag_b = QLineEdit(), QLineEdit()
        else:
            groups = tuple(group for group in inspected_groups if group.dimension == 2 and group.tag > 0)
            bounds = surface_bounds or {}
            self.tag_a, self.tag_b = _SurfaceSelector(groups, bounds), _SurfaceSelector(groups, bounds)
            for selector in (self.tag_a, self.tag_b):
                selector.currentIndexChanged.connect(
                    lambda index, menu=selector: menu.setToolTip(
                        menu.itemData(index, Qt.ItemDataRole.ToolTipRole) or ""))
        self.k.setText("1")
        self.inputs = (self.k, self.tag_a, self.t_a, self.tag_b, self.t_b)
        for label, widget in zip(("Conductivity (W/m·K)", "First surface tag",
                                  "First temperature (K)", "Second surface tag",
                                  "Second temperature (K)"), self.inputs):
            layout.addRow(label, widget)
            change = widget.currentIndexChanged if isinstance(widget, _SurfaceSelector) else widget.textChanged
            change.connect(self.invalidate)
        self.solve = QPushButton("Solve imported mesh")
        self.cancel_solve = QPushButton("Cancel solve")
        self.export = QPushButton("Export this result to VTK…")
        self.bundle = QPushButton("Export reproducible study ZIP…")
        self.close_button = QPushButton("Close")
        for widget, callback in ((self.solve, self.start), (self.cancel_solve, self.cancel),
                                 (self.export, self.export_dialog), (self.bundle, self.bundle_dialog),
                                 (self.close_button, self.reject)):
            layout.addRow(widget)
            widget.clicked.connect(callback)
        self.status = QLabel()
        self.probe = QSpinBox()
        self.probe_text = QLabel()
        self.probe.setEnabled(False)
        self.probe.valueChanged.connect(self.update_probe)
        layout.addRow("Result node (zero-based)", self.probe)
        layout.addRow(self.probe_text)
        layout.addRow(self.status)
        for label in (self.status, self.probe_text):
            label.setTextFormat(Qt.TextFormat.PlainText)
            label.setWordWrap(True)
        self.controls()

    def controls(self):
        idle = self.job is None
        for widget in (*self.inputs, self.solve, self.close_button):
            widget.setEnabled(idle)
        self.cancel_solve.setEnabled(not idle and not self.cancelled)
        self.export.setEnabled(idle and self.field is not None)
        self.bundle.setEnabled(self.export.isEnabled())
        self.probe.setEnabled(idle and self.field is not None)

    def invalidate(self):
        self.field = self.summary = self.accepted_output = None
        self.probe_text.clear()
        self.status.clear()
        self.controls()

    def start(self):
        if self.job is not None:
            return
        self.invalidate()
        try:
            self.settings = MeshSettings(*(widget.text().strip() for widget in self.inputs))
            if not self.source.is_file():
                raise ValueError("Select a regular Gmsh mesh file.")
            with self.source.open("rb") as src:
                data = src.read(self.INPUT_LIMIT + 1)
            if not data or len(data) > self.INPUT_LIMIT:
                raise ValueError("Gmsh input must be nonempty and at most 16 MiB.")
            self.input.write_bytes(data)
            self.input_hash = hashlib.sha256(data).hexdigest()
            self.vtk.unlink(missing_ok=True)
        except (OSError, ValueError) as error:
            self.status.setText(str(error))
            self.finished_study.emit(False)
            return
        self.cancelled = False
        job = self.job = QProcess(self)
        job.setProgram(self.runner)
        job.setArguments(self.settings.arguments(self.input, self.vtk))
        job.finished.connect(self.complete)
        job.errorOccurred.connect(self.process_error)
        self.controls()
        self.status.setText("Solving steady heat on the mesh snapshot…")
        job.start()

    def cancel(self):
        if self.job is not None:
            self.cancelled = True
            self.controls()
            self.job.kill()

    def process_error(self, error):
        if error == QProcess.ProcessError.FailedToStart and self.job is not None:
            self.status.setText(self.job.errorString())
            self.release(False)

    def complete(self, code, exit_status):
        if self.job is None:
            return
        ok = False
        try:
            if self.cancelled:
                self.status.setText("Imported-mesh solve cancelled.")
            elif code or exit_status != QProcess.ExitStatus.NormalExit:
                message = bytes(self.job.readAllStandardError())[:2048].decode("utf-8", "replace").strip()
                raise ValueError(message or f"Solver exited with code {code}.")
            else:
                output = bytes(self.job.readAllStandardOutput())
                info = MeshSummary.read(output)
                field = MeshField.read(self.vtk, info)
                self.accepted_vtk = field_digest(self.vtk)
                self.field, self.summary, self.accepted_output = field, info, output
                self.probe.setRange(0, info.nodes - 1)
                self.update_probe()
                self.status.setText(
                    f"{info.nodes:,} nodes · {info.tetrahedra:,} tetrahedra · "
                    f"{info.iterations:,} CG iterations\n"
                    f"{info.min_k:.8g} to {info.max_k:.8g} K · balance defect {info.balance_defect_w:.4g} W\n"
                    f"Mesh SHA-256: {self.input_hash}"
                )
                ok = True
        except (ValueError, OSError) as error:
            self.status.setText(str(error))
        self.release(ok)

    def release(self, ok):
        self.job.deleteLater()
        self.job = None
        self.controls()
        self.finished_study.emit(ok)

    def update_probe(self):
        if self.field is not None:
            point, temperature = self.field.probe(self.probe.value())
            coords = ", ".join(f"{value:.8g}" for value in point)
            self.probe_text.setText(f"({coords}) m · {temperature:.8g} K")

    def export_dialog(self):
        path, _ = QFileDialog.getSaveFileName(self, "Export imported result",
                                             "imported-temperature.vtk", "VTK results (*.vtk)")
        if path:
            self.export_to(Path(path if path.endswith(".vtk") else path + ".vtk"))

    def export_to(self, path):
        if not self.export.isEnabled():
            return False
        try:
            if path.suffix.lower() != ".vtk" or path.is_symlink() or (
                    path.exists() and (not path.is_file() or any(
                        original.exists() and path.samefile(original)
                        for original in (self.source, self.input, self.vtk)
                    ))):
                raise ValueError("Choose a separate regular .vtk destination.")
            if field_digest(self.vtk) != self.accepted_vtk:
                raise ValueError("VTK differs from the accepted field.")
            self.atomic_export(self.vtk, path)
        except (OSError, ValueError) as error:
            self.status.setText(str(error))
            return False
        return True

    def bundle_dialog(self):
        path, _ = QFileDialog.getSaveFileName(self, "Export imported study",
                                             "imported-study.zip", "Toxal study ZIP (*.zip)")
        if path:
            self.bundle_to(Path(path if path.endswith(".zip") else path + ".zip"))

    def bundle_to(self, destination):
        if not self.bundle.isEnabled():
            return False
        try:
            if destination.suffix.lower() != ".zip" or destination.is_symlink() or (
                    destination.exists() and (not destination.is_file() or any(
                        original.exists() and destination.samefile(original)
                        for original in (self.source, self.input, self.vtk)
                    ))):
                raise ValueError("Choose a separate regular .zip destination.")
            with tempfile.TemporaryDirectory(prefix="archive-", dir=self.workspace.name) as stage:
                path = Path(stage) / "study.zip"
                write_mesh_bundle(path, self.input, self.vtk, self.settings,
                                  self.accepted_output, self.input_hash, self.accepted_vtk)
                self.atomic_export(path, destination)
        except (OSError, ValueError) as error:
            self.status.setText(str(error))
            return False
        return True

    def done(self, result):
        if self.job is not None:
            self.cancel()
            return
        self.workspace.cleanup()
        super().done(result)
