"""An isolated desktop study for a tagged Gmsh mesh and steady heat."""

import csv
import hashlib
from pathlib import Path
import tempfile

from PySide6.QtCore import QProcess, Qt, Signal
from PySide6.QtWidgets import (
    QComboBox, QDialog, QFileDialog, QFormLayout, QGridLayout, QHBoxLayout, QLabel, QLineEdit, QPushButton, QScrollArea, QSpinBox, QVBoxLayout, QWidget,
)

from .mesh_bundle import MAX_TEMPERATURE_SURFACES, TENSOR_COMPONENTS, MeshSettings, field_digest, write_mesh_bundle
from .mesh_result import MeshField, MeshSummary
from .process_capture import ProcessCapture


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
        self.job_capture = None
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
        description.setMinimumHeight(3 * description.fontMetrics().lineSpacing() + 4)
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
        self.material_kind = QComboBox()
        self.material_kind.addItem("Scalar (isotropic)", False)
        self.material_kind.addItem("Symmetric tensor (mesh axes)", True)
        layout.addRow("Material conductivity", self.material_kind)
        self.inputs = (self.k, self.tag_a, self.t_a, self.tag_b, self.t_b)
        for label, widget in zip(("Conductivity (W/m·K)", "First surface tag",
                                  "First temperature (K)", "Second surface tag",
                                  "Second temperature (K)"), self.inputs):
            layout.addRow(label, widget)
            change = widget.currentIndexChanged if isinstance(widget, _SurfaceSelector) else widget.textChanged
            change.connect(self.invalidate)
        self.tensor_panel = QWidget()
        tensor_grid = QGridLayout(self.tensor_panel)
        tensor_grid.setContentsMargins(0, 0, 0, 0)
        self.tensor_fields = tuple(QLineEdit(value) for value in ("1", "1", "1", "0", "0", "0"))
        for i, (name, widget) in enumerate(zip(TENSOR_COMPONENTS, self.tensor_fields)):
            label = QLabel(name)
            label.setBuddy(widget)
            widget.setAccessibleName(f"Conductivity {name} in W/(m·K)")
            tensor_grid.addWidget(label, 0, i)
            tensor_grid.addWidget(widget, 1, i)
            widget.textChanged.connect(self.invalidate)
        layout.addRow("Tensor (W/m·K)", self.tensor_panel)
        self.tensor_label = layout.labelForField(self.tensor_panel)
        self.material_kind.currentIndexChanged.connect(self.invalidate)
        self.additional_rows = []
        extra_panel = QWidget()
        self.additional_box = QVBoxLayout(extra_panel)
        self.additional_box.setContentsMargins(0, 0, 0, 0)
        self.extra_scroll = QScrollArea()
        self.extra_scroll.setWidget(extra_panel)
        self.extra_scroll.setWidgetResizable(True)
        self.extra_scroll.setMinimumHeight(110)
        self.extra_scroll.setMaximumHeight(156)
        layout.addRow(self.extra_scroll)
        self.add_surface = QPushButton("Add temperature surface")
        self.remove_surface = QPushButton("Remove last added surface")
        layout.addRow(self.add_surface, self.remove_surface)
        self.add_surface.clicked.connect(self.add_temperature_surface)
        self.remove_surface.clicked.connect(self.remove_temperature_surface)
        self.groups = None if inspected_groups is None else groups
        self.surface_bounds = surface_bounds or {}
        self.solve = QPushButton("Solve imported mesh")
        self.cancel_solve = QPushButton("Cancel solve")
        self.export = QPushButton("Export this result to VTK…")
        self.node_csv = QPushButton("Export nodal temperatures to CSV…")
        self.cell_csv = QPushButton("Export cell heat flux to CSV…")
        self.node_csv.clicked.connect(self.export_nodes_dialog)
        self.cell_csv.clicked.connect(self.export_cells_dialog)
        tables = QWidget()
        table_row = QHBoxLayout(tables)
        table_row.setContentsMargins(0, 0, 0, 0)
        table_row.addWidget(self.node_csv, 1)
        table_row.addWidget(self.cell_csv, 1)
        self.bundle = QPushButton("Export reproducible study ZIP…")
        self.close_button = QPushButton("Close")
        for widget, callback in ((self.solve, self.start), (self.cancel_solve, self.cancel),
                                 (self.export, self.export_dialog), (tables, None),
                                 (self.bundle, self.bundle_dialog),
                                 (self.close_button, self.reject)):
            layout.addRow(widget)
            if callback is not None:
                widget.clicked.connect(callback)
        self.status = QLabel()
        self.status.setMinimumHeight(4 * self.status.fontMetrics().lineSpacing() + 4)
        self.status.setTextInteractionFlags(Qt.TextInteractionFlag.TextSelectableByMouse)
        self.probe = QSpinBox()
        self.probe_text = QLabel()
        self.probe.setEnabled(False)
        self.probe.valueChanged.connect(self.update_probe)
        layout.addRow("Result node (zero-based)", self.probe)
        layout.addRow(self.probe_text)
        self.cell_probe = QSpinBox()
        self.cell_probe_text = QLabel()
        self.cell_probe.valueChanged.connect(self.update_cell_probe)
        layout.addRow("Result tetrahedron (zero-based)", self.cell_probe)
        layout.addRow(self.cell_probe_text)
        layout.addRow(self.status)
        for label in (self.status, self.probe_text, self.cell_probe_text):
            label.setTextFormat(Qt.TextFormat.PlainText)
            label.setWordWrap(True)
        self.controls()

    def add_temperature_surface(self):
        if self.job is not None or len(self.additional_rows) + 2 >= MAX_TEMPERATURE_SURFACES:
            return
        row = QWidget()
        layout = QHBoxLayout(row)
        layout.setContentsMargins(0, 0, 0, 0)
        number = len(self.additional_rows) + 3
        selector = QLineEdit() if self.groups is None else _SurfaceSelector(self.groups, self.surface_bounds)
        temperature = QLineEdit()
        temperature.setPlaceholderText("Temperature (K)")
        selector.setAccessibleName(f"Surface {number} tag")
        temperature.setAccessibleName(f"Surface {number} temperature (K)")
        if isinstance(selector, _SurfaceSelector):
            selector.currentIndexChanged.connect(
                lambda index: selector.setToolTip(
                    selector.itemData(index, Qt.ItemDataRole.ToolTipRole) or ""))
            selector.currentIndexChanged.connect(self.invalidate)
        else:
            selector.textChanged.connect(self.invalidate)
        temperature.textChanged.connect(self.invalidate)
        layout.addWidget(QLabel(f"Surface {number}"))
        layout.addWidget(selector)
        layout.addWidget(temperature)
        self.additional_box.addWidget(row)
        self.additional_rows.append((row, selector, temperature))
        self.invalidate()

    def remove_temperature_surface(self):
        if self.job is not None or not self.additional_rows:
            return
        row, _, _ = self.additional_rows.pop()
        self.additional_box.removeWidget(row)
        row.hide()
        row.deleteLater()
        self.invalidate()

    def controls(self):
        idle = self.job is None
        tensor = self.material_kind.currentData()
        for widget in (*self.inputs, self.material_kind, self.tensor_panel, self.solve, self.close_button):
            widget.setEnabled(idle)
        self.k.setEnabled(idle and not tensor)
        self.tensor_panel.setVisible(tensor)
        self.tensor_label.setVisible(tensor)
        for row, _, _ in self.additional_rows:
            row.setEnabled(idle)
        self.extra_scroll.setVisible(bool(self.additional_rows))
        self.add_surface.setEnabled(idle and len(self.additional_rows) + 2 < MAX_TEMPERATURE_SURFACES)
        self.remove_surface.setEnabled(idle and bool(self.additional_rows))
        self.cancel_solve.setEnabled(not idle and not self.cancelled)
        self.export.setEnabled(idle and self.field is not None)
        self.bundle.setEnabled(self.export.isEnabled())
        self.node_csv.setEnabled(self.export.isEnabled())
        self.cell_csv.setEnabled(self.export.isEnabled())
        self.probe.setEnabled(idle and self.field is not None)
        self.cell_probe.setEnabled(self.probe.isEnabled())

    def invalidate(self):
        self.field = self.summary = self.accepted_output = None
        self.probe_text.clear()
        self.cell_probe_text.clear()
        self.status.clear()
        self.controls()

    def start(self):
        if self.job is not None:
            return
        self.invalidate()
        try:
            additional = tuple((selector.text().strip(), value.text().strip())
                               for _, selector, value in self.additional_rows)
            tensor = self.material_kind.currentData()
            self.settings = MeshSettings(
                None if tensor else self.k.text().strip(),
                *(widget.text().strip() for widget in self.inputs[1:]),
                additional=additional,
                conductivity_tensor=tuple(field.text().strip() for field in self.tensor_fields)
                if tensor else (),
            )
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
        self.job_capture = ProcessCapture()
        job.setProgram(self.runner)
        job.setArguments(self.settings.arguments(self.input, self.vtk))
        # Read both pipes while the solver runs, using the same limits as
        # the structured project window. Delayed signals must never affect
        # a subsequent imported-mesh solve.
        job.readyReadStandardOutput.connect(lambda: self.capture_output(job, "stdout"))
        job.readyReadStandardError.connect(lambda: self.capture_output(job, "stderr"))
        job.finished.connect(lambda code, status: self.complete(code, status, job))
        job.errorOccurred.connect(lambda error: self.process_error(error, job))
        self.controls()
        self.status.setText("Solving steady heat on the mesh snapshot…")
        job.start()

    def cancel(self):
        if self.job is not None:
            self.cancelled = True
            self.controls()
            self.job.kill()

    def capture_output(self, job, stream):
        capture = self.job_capture
        if job is not self.job or capture is None:
            return
        chunk = (job.readAllStandardOutput() if stream == "stdout"
                 else job.readAllStandardError())
        if self.cancelled:
            return
        if not capture.append(stream, chunk) and job.state() != QProcess.ProcessState.NotRunning:
            job.kill()

    def process_error(self, error, job):
        if error == QProcess.ProcessError.FailedToStart and job is self.job:
            self.status.setText(job.errorString())
            self.release(False)

    def complete(self, code, exit_status, job):
        if job is not self.job:
            return
        # Short-lived children may exit before Qt emits readyRead.
        self.capture_output(job, "stdout")
        self.capture_output(job, "stderr")
        capture = self.job_capture
        ok = False
        try:
            if self.cancelled:
                self.status.setText("Imported-mesh solve cancelled.")
            elif capture.failure is not None:
                raise ValueError(capture.failure)
            elif code or exit_status != QProcess.ExitStatus.NormalExit:
                message = capture.payload("stderr")[:2048].decode("utf-8", "replace").strip()
                raise ValueError(message or f"Solver exited with code {code}.")
            else:
                output = capture.payload("stdout")
                info = MeshSummary.read(output)
                field = MeshField.read(self.vtk, info)
                self.accepted_vtk = field_digest(self.vtk)
                self.field, self.summary, self.accepted_output = field, info, output
                self.probe.setRange(0, info.nodes - 1)
                self.update_probe()
                self.cell_probe.setRange(0, info.tetrahedra - 1)
                self.update_cell_probe()
                self.status.setText(
                    f"{info.nodes:,} nodes · {info.tetrahedra:,} tetrahedra · "
                    f"{info.iterations:,} CG iterations\n"
                    f"{info.min_k:.8g} to {info.max_k:.8g} K · balance defect {info.balance_defect_w:.4g} W\n"
                    f"Mesh SHA-256:\n{self.input_hash}"
                )
                ok = True
        except (ValueError, OSError) as error:
            self.status.setText(str(error))
        self.release(ok)

    def release(self, ok):
        job, self.job = self.job, None
        self.job_capture = None
        job.deleteLater()
        self.controls()
        self.finished_study.emit(ok)

    def update_probe(self):
        if self.field is not None:
            point, temperature = self.field.probe(self.probe.value())
            coords = ", ".join(f"{value:.8g}" for value in point)
            self.probe_text.setText(f"({coords}) m · {temperature:.8g} K")

    def update_cell_probe(self):
        if self.field is not None:
            material, flux = self.field.probe_cell(self.cell_probe.value())
            components = ", ".join(f"{value:.8g}" for value in flux)
            self.cell_probe_text.setText(f"Volume tag {material} · (qx, qy, qz) = ({components}) W/m²")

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
            self.atomic_export(self.vtk, path, expected=self.accepted_vtk)
        except (OSError, ValueError) as error:
            self.status.setText(str(error))
            return False
        return True

    def export_nodes_dialog(self):
        if not self.node_csv.isEnabled():
            return
        path, _ = QFileDialog.getSaveFileName(
            self, "Export imported nodal temperatures", "imported-temperature-nodes.csv", "CSV table (*.csv)"
        )
        if path:
            self.export_nodes_to(Path(path if path.lower().endswith(".csv") else path + ".csv"))

    def export_nodes_to(self, destination):
        if not self.node_csv.isEnabled():
            return False
        field = self.field
        rows = ((i, *field.xyz[3*i:3*i+3], temperature)
                for i, temperature in enumerate(field.temperature))
        return self._export_field_csv(destination, ("node_index", "x_m", "y_m", "z_m", "temperature_K"), rows)

    def export_cells_dialog(self):
        if not self.cell_csv.isEnabled():
            return
        path, _ = QFileDialog.getSaveFileName(
            self, "Export imported cell heat flux", "imported-cell-heat-flux.csv", "CSV table (*.csv)"
        )
        if path:
            self.export_cells_to(Path(path if path.lower().endswith(".csv") else path + ".csv"))

    def export_cells_to(self, destination):
        if not self.cell_csv.isEnabled():
            return False
        field = self.field
        rows = ((i, tag, *field.heat_flux[3*i:3*i+3]) for i, tag in enumerate(field.material))
        return self._export_field_csv(
            destination, ("cell_index", "volume_tag", "qx_W_m2", "qy_W_m2", "qz_W_m2"), rows
        )

    def _export_field_csv(self, destination, header, rows):
        try:
            if destination.suffix.lower() != ".csv" or destination.is_symlink() or (
                    destination.exists() and (not destination.is_file() or any(
                        original.exists() and destination.samefile(original)
                        for original in (self.source, self.input, self.vtk)
                    ))):
                raise ValueError("Choose a separate regular .csv destination.")
            # Stream the accepted in-memory field instead of rereading a
            # mutable scratch VTK; commit the new file only after writing it.
            with tempfile.TemporaryDirectory(prefix="field-table-", dir=self.workspace.name) as stage:
                path = Path(stage) / "field.csv"
                with path.open("w", encoding="ascii", newline="") as stream:
                    writer = csv.writer(stream, lineterminator="\n")
                    writer.writerow(header)
                    writer.writerows(rows)
                self.atomic_export(path, destination)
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
