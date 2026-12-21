"""Editors for isotropic schema-1 and constant-anisotropic schema-2 thermal projects."""
import math
import re
from fractions import Fraction

from PySide6.QtCore import QSignalBlocker, Signal, Qt
from PySide6.QtWidgets import (
    QComboBox, QFormLayout, QGridLayout, QLabel, QLineEdit, QStackedWidget,
    QTreeWidget, QTreeWidgetItem, QVBoxLayout, QWidget,
)

# The native box format uses from_chars; leading '+' and Python-only
# underscores are not portable project input. Exponent signs are allowed.
_POSITIVE_REAL = re.compile(r"(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[eE][+-]?[0-9]+)?")
_SIGNED_REAL = re.compile("-?" + _POSITIVE_REAL.pattern)
_SUBDIVISIONS = re.compile(r"[0-9]+")
_ENTITY_ID = re.compile(r"[A-Za-z][A-Za-z0-9_-]{0,63}")
# Mirror max_project_tetrahedra in model/thermal_project.hpp for UI feedback.
# The desktop regression checks the limit against the real runner.
_MAX_BOX_TETRAHEDRA = 196608
_MAX_BOX_ITERATIONS = 100000
_MAX_BOX_INPUT_CHARS = 100

SIDES = ("xmin", "xmax", "ymin", "ymax", "zmin", "zmax")
BOUNDARY_TYPES = {"insulated": "Insulated", "temperature": "Fixed temperature (K)",
                  "outward_flux": "Outward flux (W/m²)", "convection": "Convection (W/m²·K)"}
PAGES = {
    "Project": [("project", "Project ID", "untitled")],
    "Geometry": [("geometry", "Box ID", "box"), ("lx", "Length X (m)", "0.5"),
                 ("ly", "Length Y (m)", "0.5"), ("lz", "Length Z (m)", "0.5")],
    "Mesh": [("mesh", "Mesh ID", "mesh"), ("nx", "X subdivisions", "8"),
             ("ny", "Y subdivisions", "3"), ("nz", "Z subdivisions", "2")],
    "Material": [
        ("material", "Material ID", "solid"),
        ("k", "Isotropic conductivity (W/m·K)", "2"),
        ("kxx", "Kxx (W/m·K)", "2"), ("kyy", "Kyy (W/m·K)", "3"),
        ("kzz", "Kzz (W/m·K)", "4"), ("kxy", "Kxy (W/m·K)", "0.25"),
        ("kxz", "Kxz (W/m·K)", "-0.15"), ("kyz", "Kyz (W/m·K)", "0.10"),
    ],
    "Boundaries": [],
    "Study": [("study", "Study ID", "heat"), ("source", "Generation (W/m³)", "0"),
              ("iterations", "Maximum iterations", "2000"), ("relative", "Relative tolerance", "1e-13"),
              ("absolute", "Absolute tolerance", "1e-14")],
}


def _box_subdivision_count(raw):
    if len(raw) <= _MAX_BOX_INPUT_CHARS and _SUBDIVISIONS.fullmatch(raw.strip()):
        return int(raw.strip()) or None
    return None


def box_free_node_count(divisions, fixed):
    """Count nodes not belonging to any fixed-temperature box face."""
    return math.prod(count + 1 - (axis + "min" in fixed) - (axis + "max" in fixed)
                     for axis, count in zip("xyz", divisions, strict=True))


class ModelComboBox(QComboBox):
    """Do not change physical model inputs on a hover-scroll."""
    def __init__(self):
        super().__init__()
        # Retain click and tab focus, without acquiring focus from the wheel.
        self.setFocusPolicy(Qt.FocusPolicy.StrongFocus)

    def wheelEvent(self, event):
        if not self.hasFocus():
            event.ignore()
            return
        super().wheelEvent(event)


class ModelEditor(QWidget):
    changed = Signal()

    def __init__(self):
        super().__init__()
        self.fields = {}
        self.field_labels = {}
        self.token_locations = {}
        self.sides = {}
        self._boundary_modes = {}
        self._boundary_drafts = {}
        self.tree = QTreeWidget()
        self.tree.setHeaderLabel("Model builder")
        self.stack = QStackedWidget()
        layout = QVBoxLayout(self)
        layout.addWidget(self.tree, 1)
        layout.addWidget(self.stack, 2)
        for index, (page, entries) in enumerate(PAGES.items()):
            item = QTreeWidgetItem([page])
            item.setData(0, Qt.ItemDataRole.UserRole, index)
            self.tree.addTopLevelItem(item)
            pane = QWidget()
            form = QFormLayout(pane)
            for key, label, default in entries:
                field = QLineEdit(default)
                field.textChanged.connect(self.changed)
                self.fields[key] = field
                self.token_locations[field] = item, label
                form.addRow(label, field)
                self.field_labels[key] = form.labelForField(field)
            if page == "Mesh":
                self.mesh_preview = QLabel()
                self.mesh_preview.setWordWrap(True)
                self.mesh_preview.setAccessibleName("Structured box mesh estimate")
                form.addRow("Before solve", self.mesh_preview)
            if page == "Material":
                self.material_mode = ModelComboBox()
                self.material_mode.addItem("Isotropic", "isotropic")
                self.material_mode.addItem("Anisotropic tensor", "anisotropic")
                self.material_mode.setToolTip(
                    "Anisotropic entries are the symmetric Kxx, Kyy, Kzz, Kxy, Kxz, Kyz "
                    "components in global Cartesian axes."
                )
                form.insertRow(1, "Conductivity model", self.material_mode)
                self.token_locations[self.material_mode] = item, "Anisotropic tensor"
                self.material_mode.currentIndexChanged.connect(lambda _index: self._material_mode_changed())
            if page == "Boundaries":
                table = QGridLayout()
                form.addRow(table)
                for column, label in enumerate(("Side", "Condition", "Value", "Ambient (K)")):
                    table.addWidget(QLabel(label), 0, column)
                for row, side in enumerate(SIDES, start=1):
                    kind, value, ambient = ModelComboBox(), QLineEdit(), QLineEdit()
                    for key, label in BOUNDARY_TYPES.items():
                        kind.addItem(label, key)
                    value.setAccessibleName(side + " boundary value")
                    ambient.setAccessibleName(side + " ambient kelvin")
                    self.sides[side] = kind, value, ambient
                    self._boundary_modes[side] = kind.currentData()
                    self._boundary_drafts[side] = {}
                    self.token_locations[kind] = item, f"{side} boundary condition"
                    self.token_locations[value] = item, f"{side} boundary value"
                    self.token_locations[ambient] = item, f"{side} ambient temperature (K)"
                    for column, widget in enumerate((QLabel(side), kind, value, ambient)):
                        table.addWidget(widget, row, column)
                    kind.currentIndexChanged.connect(lambda _index, s=side: self._boundary_changed(s))
                    value.textChanged.connect(self.changed)
                    ambient.textChanged.connect(self.changed)
            if page == "Study":
                self.preconditioner = ModelComboBox()
                self.preconditioner.addItems(["jacobi", "ic0", "none"])
                self.preconditioner.currentIndexChanged.connect(lambda _: self.changed.emit())
                form.addRow("CG preconditioner", self.preconditioner)
            self.stack.addWidget(pane)
        self.tree.currentItemChanged.connect(
            lambda item, _: self.stack.setCurrentIndex(item.data(0, Qt.ItemDataRole.UserRole)) if item else None)
        self.tree.setCurrentItem(self.tree.topLevelItem(0))
        for key in ("nx", "ny", "nz"):
            self.fields[key].textChanged.connect(self._update_mesh_preview)
        for kind, _, _ in self.sides.values():
            kind.currentIndexChanged.connect(self._update_mesh_preview)
        self.reset_model()
        self._update_mesh_preview()

    def _update_mesh_preview(self, _value=None):
        divisions = tuple(_box_subdivision_count(self.fields[key].text())
                          for key in ("nx", "ny", "nz"))
        if None in divisions:
            self.mesh_preview.setText("Enter positive whole numbers for all three subdivisions.")
            return
        cells = 6 * math.prod(divisions)
        if cells > _MAX_BOX_TETRAHEDRA:
            count = f"{cells:,}" if cells < 10**9 else "More than 999,999,999"
            self.mesh_preview.setText(f"{count} tetrahedra. "
                                      f"Over limit: {_MAX_BOX_TETRAHEDRA:,} tetrahedra maximum.")
            return
        nodes = math.prod(count + 1 for count in divisions)
        fixed = {side for side, (kind, _, _) in self.sides.items()
                 if kind.currentData() == "temperature"}
        free = box_free_node_count(divisions, fixed)
        self.mesh_preview.setText(f"{nodes:,} nodes · {cells:,} tetrahedra · {free:,} free temperatures")

    def _boundary_changed(self, side):
        kind, value, ambient = self.sides[side]
        old_mode = self._boundary_modes[side]
        mode = kind.currentData()
        drafts = self._boundary_drafts[side]
        # Values have different physical units. A first visit must not
        # reinterpret the previous mode's input, even if both accept a number.
        if old_mode != mode:
            if old_mode != "insulated":
                drafts[old_mode] = (value.text(), ambient.text())
            self._boundary_modes[side] = mode
            with QSignalBlocker(value), QSignalBlocker(ambient):
                first, second = drafts.get(mode, ("", ""))
                value.setText(first)
                ambient.setText(second)
        self._boundary_controls(side)

    def _boundary_controls(self, side):
        kind, value, ambient = self.sides[side]
        mode = kind.currentData()
        value.setEnabled(mode != "insulated")
        ambient.setEnabled(mode == "convection")
        self.changed.emit()

    def _material_mode_changed(self):
        isotropic = self.material_mode.currentData() == "isotropic"
        for key in ("k", "kxx", "kyy", "kzz", "kxy", "kxz", "kyz"):
            visible = isotropic if key == "k" else not isotropic
            self.fields[key].setVisible(visible)
            label = self.field_labels.get(key)
            if label is not None:
                label.setVisible(visible)
        self.changed.emit()

    def set_boundary(self, side, kind, value="", ambient=""):
        combo, first, second = self.sides[side]
        # Load/reset/explicit replacement starts from the given active
        # condition only. Never revive draft inputs from a previous project.
        self._boundary_drafts[side].clear()
        self._boundary_modes[side] = kind
        with QSignalBlocker(combo), QSignalBlocker(first), QSignalBlocker(second):
            combo.setCurrentIndex(combo.findData(kind))
            first.setText(value if kind != "insulated" else "")
            second.setText(ambient if kind == "convection" else "")
        self._update_mesh_preview()
        self._boundary_controls(side)

    def reset_model(self):
        for entries in PAGES.values():
            for key, _, default in entries:
                self.fields[key].setText(default)
        self.material_mode.setCurrentIndex(self.material_mode.findData("isotropic"))
        self._material_mode_changed()
        for side in SIDES:
            self.set_boundary(side, "insulated")
        self.set_boundary("xmin", "temperature", "400")
        self.set_boundary("xmax", "convection", "12", "300")
        self.preconditioner.setCurrentText("jacobi")

    def text(self, *, focus_error=False):
        # This quick preflight localizes common box input errors. Native
        # validation still owns physical constraints and all persisted data.
        def reject(widget, reason, *, context=None):
            item, label = self.token_locations[widget]
            if focus_error:
                self.tree.setCurrentItem(item)
                widget.setFocus()
                if isinstance(widget, QLineEdit):
                    widget.selectAll()
            raise ValueError(f"{context or label}: {reason}")

        def token(widget):
            # QLineEdit's 100-character cap would silently drop suffixes
            # such as an exponent. Preserve the pasted text and refuse the
            # whole value before parsing or sending it to the runner.
            raw = widget.text()
            if len(raw) > _MAX_BOX_INPUT_CHARS:
                reject(widget, f"use at most {_MAX_BOX_INPUT_CHARS} characters; shorten this value.")
            value = raw.strip()
            if (not value or any(not 32 <= ord(c) <= 126 or c in " #" for c in value)):
                reject(widget, "enter one ASCII value with no spaces or #.")
            return value

        def positive_real(key):
            widget = self.fields[key]
            value = token(widget)
            if not _POSITIVE_REAL.fullmatch(value):
                reject(widget, "enter a finite number greater than zero.")
            number = float(value)
            if not math.isfinite(number) or number <= 0:
                reject(widget, "enter a finite number greater than zero.")
            return value

        def finite_real(widget):
            literal = token(widget)
            if not _SIGNED_REAL.fullmatch(literal) or not math.isfinite(number := float(literal)):
                reject(widget, "enter a finite number.")
            # The native parser rejects a nonzero decimal that underflows to
            # zero. Keep intentional zero (including signed zero) valid.
            mantissa = literal.lower().split("e", 1)[0]
            if number == 0 and any(digit in "123456789" for digit in mantissa):
                reject(widget, "number is too small to represent.")
            return literal, number

        f = {}
        seen_ids = {}
        for key in ("project", "geometry", "mesh", "material", "study"):
            widget = self.fields[key]
            value = token(widget)
            # Match model::valid_id and the native case-sensitive ID set.
            if not _ENTITY_ID.fullmatch(value):
                reject(widget, "start with a letter and use at most 64 characters: "
                               "ASCII letters, digits, underscores or hyphens.")
            if value in seen_ids:
                reject(widget, f"'{value}' is already used as {seen_ids[value]}; choose a distinct ID.")
            seen_ids[value] = self.token_locations[widget][1]
            f[key] = value
        f["source"], _ = finite_real(self.fields["source"])
        budget = self.fields["iterations"]
        f["iterations"] = token(budget)
        if not _SUBDIVISIONS.fullmatch(f["iterations"]):
            reject(budget, "enter a positive whole number.")
        # Strip only for checking; keep valid source spelling for the runner.
        # Avoid int() here: a pasted decimal can exceed Python's digit limit.
        significant = f["iterations"].lstrip("0")
        maximum = str(_MAX_BOX_ITERATIONS)
        if not significant or (len(significant), significant) > (len(maximum), maximum):
            reject(budget, f"enter between 1 and {_MAX_BOX_ITERATIONS} iterations.")
        relative, absolute = (self.fields[key] for key in ("relative", "absolute"))
        f["relative"], rel = finite_real(relative)
        f["absolute"], abs_tol = finite_real(absolute)
        if not 0 <= rel < 1:
            reject(relative, "enter a nonnegative number less than 1.")
        if abs_tol < 0:
            reject(absolute, "enter a nonnegative number.")
        if rel == abs_tol == 0:
            reject(absolute, "at least one of the two tolerances must be positive.")
        for key in ("lx", "ly", "lz"):
            f[key] = positive_real(key)
        tetrahedra = 6
        for key in ("nx", "ny", "nz"):
            widget = self.fields[key]
            value = token(widget)
            if (count := _box_subdivision_count(value)) is None:
                reject(widget, "enter a positive whole number.")
            if count > _MAX_BOX_TETRAHEDRA // tetrahedra:
                reject(widget, f"reduce the grid to at most {_MAX_BOX_TETRAHEDRA} tetrahedra "
                               "(6 per box subdivision).")
            tetrahedra *= count
            f[key] = value
        mode = self.material_mode.currentData()
        if mode == "isotropic":
            f["k"] = positive_real("k")
            material = f"material {f['material']} isotropic {f['k']}"
            version = "1"
        elif mode == "anisotropic":
            tensor = ("kxx", "kyy", "kzz", "kxy", "kxz", "kyz")
            f.update({key: positive_real(key) for key in tensor[:3]})
            for key in tensor[3:]:
                f[key], _ = finite_real(self.fields[key])
            # Exact checks on the parsed binary doubles avoid overflow and
            # cancellation for high-contrast tensors. This rejects only
            # definite mathematical violations; native code still decides
            # whether its normalized numerical pivots are sufficiently large.
            xx, yy, zz, xy, xz, yz = (Fraction(float(f[key])) for key in tensor)
            for key, cross, left, right, axes in (
                ("kxy", xy, xx, yy, "Kxx and Kyy"),
                ("kxz", xz, xx, zz, "Kxx and Kzz"),
                ("kyz", yz, yy, zz, "Kyy and Kzz"),
            ):
                if cross * cross >= left * right:
                    reject(self.fields[key], f"reduce the coupling between {axes}; its magnitude "
                                             "must be below the geometric mean of the two diagonals.")
            determinant = xx * (yy * zz - yz * yz) - xy * (xy * zz - yz * xz) + xz * (xy * yz - yy * xz)
            if determinant <= 0:
                reject(self.material_mode, "the three couplings together make the tensor not positive "
                                           "definite. Review Kxy, Kxz and Kyz together.")
            material = (f"material {f['material']} anisotropic " +
                        " ".join(f[key] for key in tensor))
            version = "2"
        else:
            raise ValueError("Select an isotropic or anisotropic conductivity model.")

        lines = [f"TOXAL_PROJECT {version}", f"project {f['project']}",
                 f"geometry {f['geometry']} box {f['lx']} {f['ly']} {f['lz']}",
                 f"mesh {f['mesh']} {f['geometry']} structured_tet {f['nx']} {f['ny']} {f['nz']}",
                 material,
                 f"study {f['study']} steady_heat {f['mesh']} {f['material']}",
                 f"source {f['study']} {f['source']}",
                 f"solver {f['study']} cg {self.preconditioner.currentText()} "
                 f"{f['iterations']} {f['relative']} {f['absolute']}"]

        fixed = {}
        anchored = False
        for side, (combo, value, ambient) in self.sides.items():
            kind = combo.currentData()
            if kind == "insulated":
                continue
            literal, number = finite_real(value)
            line = f"boundary {f['study']} {f['geometry']} {side} {kind} {literal}"
            if kind == "temperature":
                if number < 0:
                    reject(value, "absolute temperature must be nonnegative in kelvin.")
                for other, (other_literal, kelvin) in fixed.items():
                    if other[0] != side[0] and kelvin != number:
                        reject(value, f"{side} and {other} share an edge. Match {other}'s fixed "
                                      f"temperature ({other_literal} K) or change one condition.")
                fixed[side] = literal, number
                anchored = True
            elif kind == "convection":
                if number <= 0:
                    reject(value, "convection coefficient must be greater than zero.")
                ambient_literal, ambient_kelvin = finite_real(ambient)
                if ambient_kelvin < 0:
                    reject(ambient, "ambient temperature must be nonnegative in kelvin.")
                line += " " + ambient_literal
                anchored = True
            lines.append(line)
        if not anchored:
            reject(self.sides["xmin"][0], "Add a fixed temperature or convection on at least one face "
                                          "to define an absolute temperature.", context="Boundaries")
        return "\n".join([*lines, "end", ""])

    def load_canonical(self, text):
        # Input comes exclusively from the C++ runner's canonical 'show' response.
        rows = [line.split() for line in text.splitlines()]
        if (len(rows) < 9 or len(rows[0]) != 2 or rows[0][0] not in {"TOXAL_PROJECT", "\x4e\x4f\x56\x41_PROJECT"} or
                rows[0][1] not in {"1", "2"} or rows[-1] != ["end"]):
            raise ValueError("The solver returned an unsupported project format.")
        version = rows[0][1]
        project, geometry, mesh, material, study, source, solver = rows[1:8]
        for row, name, width in (
            (project, "project", 2), (geometry, "geometry", 6), (mesh, "mesh", 7),
            (study, "study", 5), (source, "source", 3), (solver, "solver", 7),
        ):
            if len(row) != width or row[0] != name:
                raise ValueError(f"The solver returned an invalid {name} record.")
        if geometry[2] != "box":
            raise ValueError("The solver returned an unsupported geometry record.")
        if mesh[2:4] != [geometry[1], "structured_tet"]:
            raise ValueError("The solver returned an inconsistent mesh record.")
        if len(material) < 3 or material[0] != "material":
            raise ValueError("The solver returned an invalid material record.")
        if material[2] == "isotropic" and len(material) == 4:
            material_mode = "isotropic"
            # Opening a project must replace both editor modes. Seed a
            # tensor equivalent to the loaded scalar, not the previous
            # document's hidden tensor fields.
            k = material[3]
            material_values = {"k": k, "kxx": k, "kyy": k, "kzz": k,
                               "kxy": "0", "kxz": "0", "kyz": "0"}
        elif version == "2" and material[2] == "anisotropic" and len(material) == 9:
            material_mode = "anisotropic"
            material_values = dict(zip(
                ("kxx", "kyy", "kzz", "kxy", "kxz", "kyz"),
                material[3:], strict=True
            ))
            # There is no unique scalar equivalent to a general tensor.
            # Force a deliberate choice instead of reviving the last scalar.
            material_values["k"] = ""
        else:
            raise ValueError("The solver returned an unsupported conductivity record.")

        if study[2:] != ["steady_heat", mesh[1], material[1]]:
            raise ValueError("The solver returned an inconsistent study record.")
        if source[1] != study[1]:
            raise ValueError("The solver returned an inconsistent source record.")
        if (solver[1:3] != [study[1], "cg"] or
                self.preconditioner.findText(solver[3]) < 0):
            raise ValueError("The solver returned an unsupported solver record.")

        values = {"project": project[1], "geometry": geometry[1], "mesh": mesh[1],
                  "material": material[1], "study": study[1], "source": source[2],
                  "iterations": solver[4], "relative": solver[5], "absolute": solver[6]}
        values.update(material_values)
        values.update(zip(("lx", "ly", "lz"), geometry[3:6], strict=True))
        values.update(zip(("nx", "ny", "nz"), mesh[4:7], strict=True))
        # Decode all boundary rows before applying any values to the editor.
        # In particular, passing malformed rows to set_boundary can otherwise
        # leave the editor showing a different model from the accepted result.
        selections = {}
        for row in rows[8:-1]:
            if len(row) < 5:
                raise ValueError("The solver returned an invalid boundary record.")
            record, study_id, geometry_id, side, kind, *parameters = row
            arity = {"temperature": 1, "outward_flux": 1, "convection": 2}
            if (record != "boundary" or study_id != values["study"] or
                    geometry_id != values["geometry"] or side not in SIDES or
                    side in selections or len(parameters) != arity.get(kind)):
                raise ValueError("The solver returned an invalid boundary record.")
            selections[side] = (kind, *parameters)

        self.material_mode.setCurrentIndex(self.material_mode.findData(material_mode))
        for key, value in values.items():
            self.fields[key].setText(value)
        self._material_mode_changed()
        self.preconditioner.setCurrentText(solver[3])
        for side in SIDES:
            self.set_boundary(side, *selections.get(side, ["insulated"]))
