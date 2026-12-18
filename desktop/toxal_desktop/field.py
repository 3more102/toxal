"""Read the nodal field produced by toxal-run and display selectable grid planes."""
from array import array
from dataclasses import dataclass
import hashlib
import math

from PySide6.QtCore import QPointF, QRectF, Qt, Signal
from PySide6.QtGui import QColor, QImage, QLinearGradient, QPainter
from PySide6.QtWidgets import QCheckBox, QComboBox, QHBoxLayout, QLabel, QSlider, QVBoxLayout, QWidget


@dataclass
class NodalField:
    axes: list
    values: array
    source_digest: dict | None = None

    def value(self, index):
        x, y, z = index
        return self.values[x + len(self.axes[0]) * (y + len(self.axes[1]) * z)]

    def slice_samples(self, normal, level):
        """Yield the displayed plane's nodes, in columns first, then rows."""
        if normal not in range(3) or not 0 <= level < len(self.axes[normal]):
            raise ValueError("Unsupported temperature slice.")
        u, v = [axis for axis in range(3) if axis != normal]
        index = [0, 0, 0]
        index[normal] = level
        for index[v] in range(len(self.axes[v])):
            for index[u] in range(len(self.axes[u])):
                yield (*(axis[n] for axis, n in zip(self.axes, index)), self.value(index))

    def verify_box_axes(self, divisions, lengths):
        for name, axis, cells, length in zip("xyz", self.axes, divisions, lengths):
            if not math.isfinite(length) or length <= 0 or axis[0] != 0 or axis[-1] != length:
                raise ValueError(f"Solver field {name}-extent disagrees with the staged box.")
            step = length / cells
            for i in range(1, cells):
                expected = i * step
                # Match the native uniform-box formula, allowing roundoff
                # across runtime floating-point implementations.
                if abs(axis[i] - expected) > 2 * math.ulp(expected):
                    raise ValueError(f"Solver field {name}-coordinates disagree with the staged box.")

    def verify_fixed_temperatures(self, prescribed):
        """Check each prescribed face against the solver's nodal temperatures."""
        for side, token in prescribed:
            expected = float(token)
            if not math.isfinite(expected) or expected < 0:
                raise ValueError(f"Invalid fixed temperature for the {side} face.")
            axis = "xyz".index(side[0])
            level = 0 if side.endswith("min") else len(self.axes[axis]) - 1
            for _, _, _, actual in self.slice_samples(axis, level):
                # Native box solves pin these degrees of freedom to the exact
                # input double and serialize VTK with round-trip precision.
                if actual != expected:
                    raise ValueError(f"Solver field violates the fixed temperature on the {side} face.")

    @classmethod
    def read(cls, path, divisions):
        shape = tuple(n + 1 for n in divisions)
        cells = 6 * math.prod(divisions)
        if min(divisions) < 1 or cells > 196608:
            raise ValueError("Unsupported result dimensions.")
        digest = hashlib.sha256()
        size = 0

        def count_record(data):
            nonlocal size
            size += len(data)
            if size > 128 * 1024**2:
                raise ValueError("Solver field exceeds the supported size.")
            digest.update(data)

        with path.open("rb") as src:
            def line():
                data = src.readline(512)
                if not data or len(data) == 512:
                    raise ValueError("Truncated or invalid solver field record.")
                count_record(data)
                return data.decode("ascii").strip()

            def expect(value):
                if line() != value:
                    raise ValueError(f"Expected solver field record {value!r}.")

            expect("# vtk DataFile Version 3.0")
            line()  # Dataset title.
            expect("ASCII")
            expect("DATASET UNSTRUCTURED_GRID")
            count = math.prod(shape)
            expect(f"POINTS {count} double")
            axes = [array("d"), array("d"), array("d")]
            for node in range(count):
                coords = tuple(map(float, line().split()))
                if len(coords) != 3 or not all(map(math.isfinite, coords)):
                    raise ValueError("Invalid mesh coordinate.")
                index = (node % shape[0], node // shape[0] % shape[1], node // (shape[0] * shape[1]))
                for axis, i, coordinate in zip(axes, index, coords):
                    if i == len(axis):
                        if axis and coordinate <= axis[-1]:
                            raise ValueError("A structured mesh axis is not increasing.")
                        axis.append(coordinate)
                    elif axis[i] != coordinate:
                        raise ValueError("Result coordinates disagree with the structured mesh.")
            expect(f"CELLS {cells} {5 * cells}")
            referenced = bytearray(count)
            # Canonical corner IDs use x + 2*y + 4*z. These are the six
            # body-diagonal tetrahedra emitted by make_box_mesh_3d().
            expected_tetrahedra = {
                (0, 1, 3, 7): 0,
                (0, 2, 3, 7): 1,
                (0, 2, 6, 7): 2,
                (0, 4, 6, 7): 3,
                (0, 4, 5, 7): 4,
                (0, 1, 5, 7): 5,
            }
            cube_masks = bytearray(math.prod(divisions))
            for _ in range(cells):
                words = line().split()
                if len(words) != 5 or words[0] != "4":
                    raise ValueError("Invalid tetrahedral connectivity record.")
                try:
                    nodes = tuple(int(word, 10) for word in words[1:])
                except ValueError as error:
                    raise ValueError("Invalid tetrahedral node index.") from error
                if len(set(nodes)) != 4 or any(node < 0 or node >= count for node in nodes):
                    raise ValueError("Tetrahedron contains duplicate or out-of-range node indices.")
                grid = tuple(
                    (node % shape[0], node // shape[0] % shape[1],
                     node // (shape[0] * shape[1]))
                    for node in nodes
                )
                lower = tuple(min(point[axis] for point in grid) for axis in range(3))
                if any(max(point[axis] for point in grid) - lower[axis] != 1
                       for axis in range(3)):
                    raise ValueError("Tetrahedron does not occupy one structured mesh cell.")
                local_tetrahedron = tuple(sorted(
                    (point[0] - lower[0]) + 2 * (point[1] - lower[1]) +
                    4 * (point[2] - lower[2]) for point in grid
                ))
                pattern = expected_tetrahedra.get(local_tetrahedron)
                if pattern is None:
                    raise ValueError("Tetrahedron does not match TOXAL's six-tetrahedron cell split.")
                cube = lower[0] + divisions[0] * (lower[1] + divisions[1] * lower[2])
                bit = 1 << pattern
                if cube_masks[cube] & bit:
                    raise ValueError("Duplicate tetrahedron in structured mesh cell.")
                cube_masks[cube] |= bit
                for node in nodes:
                    referenced[node] = 1
            if not all(referenced) or any(mask != 0b111111 for mask in cube_masks):
                raise ValueError("Tetrahedral connectivity does not cover the native structured mesh.")
            expect(f"CELL_TYPES {cells}")
            for _ in range(cells):
                expect("10")
            expect(f"POINT_DATA {count}")
            expect("SCALARS temperature double 1")
            expect("LOOKUP_TABLE default")
            values = array("d", (float(line()) for _ in range(count)))
            if not all(math.isfinite(t) and t >= 0 for t in values):
                raise ValueError("Invalid absolute temperature in result.")
            # The existing reader accepts trailing native metadata. Bind its
            # bytes to any export, even though the viewer only reads nodal data.
            while chunk := src.read(65536):
                count_record(chunk)
        return cls(axes, values, {"bytes": size, "sha256": digest.hexdigest()})


STOPS = ((24, 47, 86), (30, 105, 141), (43, 158, 151), (159, 203, 106), (253, 224, 86))


def colors():
    palette = []
    for index in range(256):
        position = index / 255 * (len(STOPS) - 1)
        left = min(int(position), len(STOPS) - 2)
        f = position - left
        palette.append(QColor(*(round(a + f * (b - a)) for a, b in zip(STOPS[left], STOPS[left + 1]))))
    return palette


class SliceCanvas(QWidget):
    probed = Signal(str)

    def __init__(self):
        super().__init__()
        self.field = None
        self.palette_colors = colors()
        self.image = QImage()
        self.normal = 2
        self.level = 0
        self.selected = None
        self.fill_plot = False
        self.setMinimumSize(260, 230)
        self.setAccessibleName("Temperature field")
        self.setAccessibleDescription("Click a node or press Enter to probe. Use arrow keys to move.")

    def set_field(self, field):
        self.field = field
        self.setFocusPolicy(Qt.FocusPolicy.StrongFocus if field is not None else Qt.FocusPolicy.NoFocus)
        self.selected = None
        if field:
            self.low, self.high = min(field.values), max(field.values)
        self.update()

    def set_plane(self, normal, level):
        self.normal, self.level = normal, level
        self.selected = None
        if self.field:
            self.u, self.v = [axis for axis in range(3) if axis != normal]
            self.w = len(self.field.axes[self.u])
            self.h = len(self.field.axes[self.v])
            self.image = QImage(self.w, self.h, QImage.Format.Format_RGB32)
            index = [0, 0, 0]
            index[normal] = level
            span = self.high - self.low
            for j in range(self.h):
                index[self.v] = j
                for i in range(self.w):
                    index[self.u] = i
                    fraction = (self.field.value(index) - self.low) / span if span else 0.5
                    self.image.setPixelColor(i, self.h - 1 - j, self.palette_colors[round(255 * fraction)])
        self.update()

    def set_fill_plot(self, enabled):
        self.fill_plot = enabled
        self.update()

    def plot_rect(self):
        w, h = self.width() - 90, self.height() - 110
        if not self.fill_plot:
            dx, dy = (self.field.axes[a][-1] - self.field.axes[a][0] for a in (self.u, self.v))
            scale = min(w / dx, h / dy)
            w, h = dx * scale, dy * scale
        return QRectF((self.width() - w) / 2, (self.height() - h) / 2 - 12, w, h)

    def paintEvent(self, _event):
        painter = QPainter(self)
        painter.fillRect(self.rect(), self.palette().base())
        painter.setPen(self.palette().text().color())
        if not self.field or self.image.isNull():
            painter.drawText(self.rect(), Qt.AlignmentFlag.AlignCenter, "Solve the study to inspect temperature.")
            return
        rect = self.plot_rect()
        painter.drawImage(rect, self.image, QRectF(0.5, 0.5, self.w - 1, self.h - 1))
        painter.drawRect(rect)
        if self.hasFocus():
            painter.setPen(self.palette().highlight().color())
            painter.drawRect(self.rect().adjusted(1, 1, -2, -2))
            painter.setPen(self.palette().text().color())
        painter.drawText(QPointF(rect.left(), rect.bottom() + 20),
                         f"{'XYZ'[self.u]}   0 – {self.field.axes[self.u][-1]:.6g} m")
        painter.drawText(QPointF(rect.left(), rect.top() - 9),
                         f"{'XYZ'[self.v]}   0 – {self.field.axes[self.v][-1]:.6g} m")
        legend = QRectF(45, self.height() - 28, self.width() - 90, 8)
        labels = QRectF(legend.left(), legend.bottom(), legend.width(), 17)
        if self.low == self.high:
            # A uniform field uses the palette midpoint, not its full range.
            painter.fillRect(legend, self.palette_colors[128])
            painter.drawText(labels, Qt.AlignmentFlag.AlignHCenter, f"{self.low:.7g} K")
        else:
            gradient = QLinearGradient(legend.topLeft(), legend.topRight())
            for i, rgb in enumerate(STOPS):
                gradient.setColorAt(i / (len(STOPS) - 1), QColor(*rgb))
            painter.fillRect(legend, gradient)
            painter.drawText(labels, Qt.AlignmentFlag.AlignLeft, f"{self.low:.7g} K")
            painter.drawText(labels, Qt.AlignmentFlag.AlignRight, f"{self.high:.7g} K")
        if self.selected:
            i, j = self.selected
            point = QPointF(rect.left() + rect.width() * i / (self.w - 1),
                            rect.bottom() - rect.height() * j / (self.h - 1))
            painter.setPen(Qt.GlobalColor.white)
            painter.drawEllipse(point, 5, 5)
            painter.setPen(Qt.GlobalColor.black)
            painter.drawEllipse(point, 6, 6)

    def focusInEvent(self, event):
        super().focusInEvent(event)
        self.update()

    def focusOutEvent(self, event):
        super().focusOutEvent(event)
        self.update()

    def keyPressEvent(self, event):
        if self.field is None:
            return super().keyPressEvent(event)
        key = event.key()
        offsets = {
            Qt.Key.Key_Left: (-1, 0), Qt.Key.Key_Right: (1, 0),
            Qt.Key.Key_Down: (0, -1), Qt.Key.Key_Up: (0, 1),
            Qt.Key.Key_Return: (0, 0), Qt.Key.Key_Enter: (0, 0), Qt.Key.Key_Space: (0, 0),
        }
        if key not in offsets:
            return super().keyPressEvent(event)
        i, j = self.selected if self.selected is not None else ((self.w - 1) // 2, (self.h - 1) // 2)
        dx, dy = offsets[key]
        self.probe_node(min(self.w - 1, max(0, i + dx)), min(self.h - 1, max(0, j + dy)))
        event.accept()

    def mousePressEvent(self, event):
        if not self.field or event.button() != Qt.MouseButton.LeftButton:
            return
        rect = self.plot_rect()
        point = event.position()
        if not rect.contains(point):
            return
        i = round((point.x() - rect.left()) * (self.w - 1) / rect.width())
        j = round((rect.bottom() - point.y()) * (self.h - 1) / rect.height())
        self.probe_node(i, j)

    def probe_node(self, i, j):
        index = [0, 0, 0]
        index[self.normal], index[self.u], index[self.v] = self.level, i, j
        xyz = ", ".join(f"{self.field.axes[axis][node]:.7g}" for axis, node in enumerate(index))
        self.selected = i, j
        self.probed.emit(f"({xyz}) m    {self.field.value(index):.10g} K")
        self.update()


class FieldView(QWidget):
    def __init__(self):
        super().__init__()
        self.canvas = SliceCanvas()
        self.plane = QComboBox()
        self.plane.addItems(["YZ", "XZ", "XY"])
        self.plane.setCurrentIndex(2)
        self.slider = QSlider(Qt.Orientation.Horizontal)
        self.position = QLabel()
        self.probe = QLabel()
        self.probe.setTextInteractionFlags(Qt.TextInteractionFlag.TextSelectableByMouse |
                                           Qt.TextInteractionFlag.TextSelectableByKeyboard)
        self.fill_plot = QCheckBox("Fill plot (not to scale)")
        self.fill_plot.setToolTip("Stretch only the display to probe a thin slice. Geometry is not to scale.")
        controls = QHBoxLayout()
        controls.addWidget(QLabel("Slice"))
        controls.addWidget(self.plane)
        controls.addWidget(self.slider, 1)
        controls.addWidget(self.position)
        controls.addWidget(self.fill_plot)
        layout = QVBoxLayout(self)
        layout.addLayout(controls)
        layout.addWidget(self.canvas, 1)
        layout.addWidget(self.probe)
        self.canvas.probed.connect(self.probe.setText)
        self.fill_plot.toggled.connect(self.canvas.set_fill_plot)
        self.plane.currentIndexChanged.connect(self._plane_changed)
        self.slider.valueChanged.connect(self._slice_changed)
        self.set_field(None)

    def set_field(self, field):
        previous = self.canvas.field
        same_grid = field is not None and previous is not None and field.axes == previous.axes
        selected = self.canvas.selected if same_grid else None
        self.canvas.set_field(field)
        self.plane.setEnabled(field is not None)
        self.slider.setEnabled(field is not None)
        self.fill_plot.setEnabled(field is not None)
        if same_grid:
            # Keep the comparison plane and probe, but read the new field.
            self._slice_changed()
            if selected is not None:
                self.canvas.probe_node(*selected)
        else:
            self._plane_changed()

    def _plane_changed(self):
        field = self.canvas.field
        if field:
            count = len(field.axes[self.plane.currentIndex()])
            self.slider.blockSignals(True)
            self.slider.setRange(0, count - 1)
            self.slider.setValue((count - 1) // 2)
            self.slider.blockSignals(False)
        self._slice_changed()

    def _slice_changed(self):
        axis, index = self.plane.currentIndex(), self.slider.value()
        self.canvas.set_plane(axis, index)
        field = self.canvas.field
        self.position.setText(f"{'XYZ'[axis]} = {field.axes[axis][index]:.7g} m" if field else "")
        self.probe.setText("Click a node or focus the field and press Enter. Use arrows to move." if field else "")
