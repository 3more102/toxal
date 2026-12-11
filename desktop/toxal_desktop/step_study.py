"""Controlled STEP conversion and hand-off to the standard mesh study."""

import math
from pathlib import Path
import subprocess
import tempfile
from threading import Event

from PySide6.QtCore import Qt, QThread, Signal
from PySide6.QtWidgets import (
    QDialog, QFileDialog, QFormLayout, QLabel, QLineEdit, QPlainTextEdit, QPushButton,
)

from .mesh_study import MeshStudyDialog
from .step_mesh import mesh_step


class _Conversion(QThread):
    def __init__(self, parent, step, mesh, size_m, gmsh, runner):
        super().__init__(parent)
        self.args = (step, mesh, size_m, gmsh, runner)
        self.cancel_requested = Event()
        self.result = None
        self.error = None

    def run(self):
        try:
            self.result = mesh_step(*self.args, cancel=self.cancel_requested)
        except (ValueError, OSError, subprocess.TimeoutExpired) as error:
            self.error = str(error)


class StepStudyDialog(QDialog):
    converted = Signal(bool)

    def __init__(self, parent, runner, gmsh, source, atomic_export):
        super().__init__(parent)
        self.runner = runner
        self.gmsh = Path(gmsh)
        self.source = Path(source)
        self.atomic_export = atomic_export
        self.workspace = tempfile.TemporaryDirectory(prefix="toxal-step-study-")
        self.mesh = Path(self.workspace.name) / "converted.msh"
        self.job = None
        self.conversion = None
        self.setWindowTitle("Convert STEP and solve steady heat")
        self.setMinimumWidth(580)
        layout = QFormLayout(self)
        intro = QLabel(f"{self.source.name}\nOne solid only. Gmsh converts STEP coordinates to metres. "
                       "Review surface tags before choosing the two temperature faces.")
        intro.setTextFormat(Qt.TextFormat.PlainText)
        intro.setWordWrap(True)
        layout.addRow(intro)
        self.size = QLineEdit("0.025")
        self.size.textChanged.connect(self.invalidate)
        layout.addRow("Target mesh spacing (m)", self.size)
        self.convert = QPushButton("Convert STEP")
        self.cancel_conversion = QPushButton("Cancel conversion")
        self.export = QPushButton("Export accepted mesh…")
        self.solve = QPushButton("Open steady heat study…")
        self.close_button = QPushButton("Close")
        for widget, callback in ((self.convert, self.start), (self.cancel_conversion, self.cancel),
                                 (self.export, self.export_dialog), (self.solve, self.solve_dialog),
                                 (self.close_button, self.reject)):
            layout.addRow(widget)
            widget.clicked.connect(callback)
        self.status = QPlainTextEdit()
        self.status.setReadOnly(True)
        self.status.setAccessibleName("STEP conversion status and physical groups")
        layout.addRow(self.status)
        self.controls()

    def controls(self):
        idle = self.job is None
        for widget in (self.size, self.convert, self.close_button):
            widget.setEnabled(idle)
        self.cancel_conversion.setEnabled(not idle and not self.job.cancel_requested.is_set())
        self.export.setEnabled(idle and self.conversion is not None)
        self.solve.setEnabled(idle and self.conversion is not None)

    def invalidate(self):
        self.conversion = None
        self.status.clear()
        self.controls()

    def start(self):
        if self.job is not None:
            return
        self.invalidate()
        try:
            spacing = float(self.size.text().strip())
            if not math.isfinite(spacing) or spacing <= 0:
                raise ValueError("Mesh spacing must be positive and finite.")
        except ValueError as error:
            self.status.setPlainText(str(error))
            self.converted.emit(False)
            return
        job = self.job = _Conversion(self, self.source, self.mesh, spacing, self.gmsh, Path(self.runner))
        job.finished.connect(self.completed)
        self.status.setPlainText("Converting STEP with the installed Gmsh…")
        self.controls()
        job.start()

    def cancel(self):
        if self.job is not None:
            self.job.cancel_requested.set()
            self.controls()
            self.status.setPlainText("Cancelling STEP conversion…")

    def completed(self):
        job, self.job = self.job, None
        self.conversion = None if job.cancel_requested.is_set() else job.result
        if self.conversion is not None:
            text = self.conversion.inspection.describe("Converted STEP").splitlines()
            text[0] = "Verified mesh (metre coordinates). Review the physical surface IDs."
            text[2] = text[2].replace("source units", "m")
            text[3] = text[3].replace("source units³", "m³")
            text.extend(f"CAD surface {tag} bounds: {coords}"
                        for tag, coords in self.conversion.describe_bounds().items())
            self.status.setPlainText("\n".join(text))
        elif job.cancel_requested.is_set():
            self.status.setPlainText("STEP conversion cancelled.")
        else:
            self.status.setPlainText(job.error or "No verified mesh was produced.")
        job.deleteLater()
        self.controls()
        self.converted.emit(self.conversion is not None)

    def export_dialog(self):
        if self.conversion is None:
            return
        target, _ = QFileDialog.getSaveFileName(self, "Export accepted mesh", "converted.msh",
                                               "Gmsh meshes (*.msh)")
        if not target:
            return
        destination = Path(target if target.lower().endswith(".msh") else target + ".msh")
        try:
            if destination.is_symlink() or (destination.exists() and (
                    not destination.is_file() or destination.samefile(self.mesh)
                    or (self.source.exists() and destination.samefile(self.source)))):
                raise ValueError("Choose a separate regular .msh destination.")
            self.atomic_export(self.mesh, destination)
        except (OSError, ValueError) as error:
            self.status.setPlainText(str(error))

    def load_study(self):
        if self.conversion is not None:
            return MeshStudyDialog(self, self.runner, self.mesh, self.atomic_export,
                                   inspected_groups=self.conversion.inspection.groups,
                                   surface_bounds=self.conversion.describe_bounds())

    def solve_dialog(self):
        dialog = self.load_study()
        if dialog is not None:
            try:
                dialog.exec()
            finally:
                dialog.deleteLater()

    def done(self, result):
        if self.job is not None:
            self.cancel()
            return
        self.workspace.cleanup()
        super().done(result)
