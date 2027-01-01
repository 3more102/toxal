"""Read the nodal field produced by toxal-run and display selectable grid planes."""
from array import array
from collections import OrderedDict
from dataclasses import dataclass
import hashlib
from itertools import permutations
import math

from PySide6.QtCore import QPointF, QRectF, Qt, Signal
from PySide6.QtGui import QColor, QFont, QImage, QKeySequence, QLinearGradient, QPainter
from PySide6.QtWidgets import (QApplication, QCheckBox, QComboBox, QHBoxLayout, QLabel,
                               QPushButton, QSlider, QVBoxLayout, QWidget)


def _box_tetrahedron_patterns():
    # Native make_box_mesh_3d uses these positively oriented vertex orders.
    # Index cube corners as x + 2*y + 4*z. Even permutations preserve the
    # signed volume; odd permutations invert it without changing topology.
    native = ((0, 1, 3, 7), (0, 3, 2, 7), (0, 2, 6, 7),
              (0, 6, 4, 7), (0, 4, 5, 7), (0, 5, 1, 7))
    patterns = {}
    for order in permutations(range(4)):
        odd = sum(order[i] > order[j] for i in range(4) for j in range(i+1, 4)) % 2
        for index, tet in enumerate(native, start=1):
            patterns[tuple(tet[i] for i in order)] = -index if odd else index
    return patterns


_BOX_TETRAHEDRON_PATTERNS = _box_tetrahedron_patterns()


def _check_fourier_flux(cell, vector, encoded, axes, shape, values, conductivity):
    # Packed node chains retain file-cell ordering without Python tuples
    # per cell. For a validated monotone box tetrahedron, each edge in the
    # sorted chain changes exactly one axis and supplies one P1 derivative.
    a, b, c, d = encoded[4 * cell:4 * cell + 4]
    sx, sy, _ = shape
    area_stride = sx * sy
    gradient = [0.] * 3
    steps = [0.] * 3
    for start, end in ((a, b), (b, c), (c, d)):
        stride = end - start
        if stride == 1:
            axis, i = 0, start % sx
        elif stride == sx:
            axis, i = 1, start // sx % sy
        else:
            axis, i = 2, start // area_stride
        step = axes[axis][i + 1] - axes[axis][i]
        steps[axis] = step
        gradient[axis] = (values[end] - values[start]) / step
    spacing = max(math.ulp(values[n]) for n in (a, b, c, d))
    for row, actual in zip(conductivity, vector, strict=True):
        try:
            expected = -math.fsum(k * g for k, g in zip(row, gradient) if k)
            # Nodal serialization is exact. Allow for cancellation in the
            # native basis assembly at the absolute nodal-temperature scale.
            bound = 64 * (math.fsum(abs(k) * (spacing / step)
                                    for k, step in zip(row, steps) if k)
                          + math.ulp(max(abs(expected), abs(actual))))
        except (OverflowError, ValueError) as error:
            raise ValueError(f"Fourier heat flux is out of range for cell {cell}.") from error
        if (not math.isfinite(expected) or not math.isfinite(bound)
                or abs(actual - expected) > bound):
            raise ValueError(f"Solver field disagrees with Fourier heat flux for cell {cell}.")


@dataclass
class NodalField:
    axes: list
    values: array
    source_digest: dict | None = None
    volume_average_kelvin: float | None = None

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

    def slice_area_average(self, normal, level):
        """Integrate the P1 temperature trace over a native box grid plane."""
        if normal not in range(3) or not 0 <= level < len(self.axes[normal]):
            raise ValueError("Unsupported temperature slice.")
        u, v = [axis for axis in range(3) if axis != normal]
        x, y, _ = map(len, self.axes)
        strides = (1, x, x * y)
        w, h = len(self.axes[u]), len(self.axes[v])
        first = level * strides[normal]
        nodes = array("d", (self.values[first + i * strides[u] + j * strides[v]]
                            for j in range(h) for i in range(w)))
        low, high = min(nodes), max(nodes)
        if low == high:
            return low
        span = high - low

        def widths(axis):
            scale = axis[-1] - axis[0]
            return [(b - a) / scale for a, b in zip(axis, axis[1:])]

        # Every validated cube uses the native six-tet split. Any rectangle
        # on a grid plane has a diagonal from low-low to high-high. Its two
        # equal-area triangles together count the diagonal vertices twice
        # and the other two once. Work with fractions of area and range to
        # avoid overflowing in area products or sums of large temperatures.
        widths_u = widths(self.axes[u])
        terms = math.fsum(
            (du * dv / 6) * (
                2 * ((nodes[j*w+i] - low) / span + (nodes[(j+1)*w+i+1] - low) / span)
                + (nodes[j*w+i+1] - low) / span + (nodes[(j+1)*w+i] - low) / span
            )
            for j, dv in enumerate(widths(self.axes[v]))
            for i, du in enumerate(widths_u)
        )
        return min(high, low + span * min(1., terms))

    def line_samples(self, normal, i, j):
        """Yield solved nodes normal to a slice through its selected (u,v)."""
        if normal not in range(3):
            raise ValueError("Unsupported temperature line axis.")
        u, v = [axis for axis in range(3) if axis != normal]
        if not (0 <= i < len(self.axes[u]) and 0 <= j < len(self.axes[v])):
            raise ValueError("Unsupported temperature line position.")
        index = [0, 0, 0]
        index[u], index[v] = i, j
        for index[normal] in range(len(self.axes[normal])):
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
    def read(cls, path, divisions, *, source_density=None, cell_row=None, stop=None,
             conductivity=None, staged_box=None):
        """Read the validated field; optional callback stages each cell CSV row."""
        centroids = array("d") if cell_row is not None else None
        encoded = array("I") if conductivity is not None else None
        shape = tuple(n + 1 for n in divisions)
        cells = 6 * math.prod(divisions)
        if min(divisions) < 1 or cells > 196608:
            raise ValueError("Unsupported result dimensions.")
        digest = hashlib.sha256()
        size = 0
        records = 0

        def count_record(data):
            nonlocal size, records
            if stop is not None:
                records += 1
                if records % 1024 == 1:
                    # Give the Qt owner thread regular opportunities to run
                    # Python callbacks during a CPU-bound numeric scan.
                    if stop.wait(0.00025):
                        raise InterruptedError("Solver field read cancelled.")
                elif records % 256 == 1 and stop.is_set():
                    raise InterruptedError("Solver field read cancelled.")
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
            incidence = bytearray(count)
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
                if centroids is not None:
                    centroids.extend(math.fsum(axes[d][point[d]] / 4 for point in grid) for d in range(3))
                lower = tuple(min(point[axis] for point in grid) for axis in range(3))
                if any(max(point[axis] for point in grid) - lower[axis] != 1
                       for axis in range(3)):
                    raise ValueError("Tetrahedron does not occupy one structured mesh cell.")
                local_tetrahedron = tuple(
                    (point[0] - lower[0]) + 2 * (point[1] - lower[1]) +
                    4 * (point[2] - lower[2]) for point in grid
                )
                pattern = _BOX_TETRAHEDRON_PATTERNS.get(local_tetrahedron, 0)
                if pattern == 0:
                    raise ValueError("Tetrahedron does not match TOXAL's six-tetrahedron cell split.")
                if pattern < 0:
                    raise ValueError("Inverted tetrahedron in structured mesh cell.")
                cube = lower[0] + divisions[0] * (lower[1] + divisions[1] * lower[2])
                bit = 1 << (pattern - 1)
                if cube_masks[cube] & bit:
                    raise ValueError("Duplicate tetrahedron in structured mesh cell.")
                cube_masks[cube] |= bit
                if encoded is not None:
                    encoded.extend(sorted(nodes))
                for node in nodes:
                    incidence[node] += 1
            if not all(incidence) or any(mask != 0b111111 for mask in cube_masks):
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
            field = cls(axes, values)
            if staged_box is not None:
                lengths, fixed = staged_box
                field.verify_box_axes(divisions, lengths)
                field.verify_fixed_temperatures(fixed)
            # The box runner writes cell fields used by downstream VTK tools,
            # even though the desktop slice displays only nodal temperature.
            expect(f"CELL_DATA {cells}")
            expect("SCALARS material_id int 1")
            expect("LOOKUP_TABLE default")
            for _ in range(cells):
                if line() != "1":
                    raise ValueError("Invalid material ID in single-material box field.")
            expect("SCALARS heat_generation double 1")
            expect("LOOKUP_TABLE default")
            for _ in range(cells):
                value = float(line())
                if not math.isfinite(value) or (source_density is not None and value != source_density):
                    raise ValueError("Solver field heat generation disagrees with the staged box.")
            expect("VECTORS heat_flux double")
            for cell_id in range(cells):
                try:
                    vector = tuple(map(float, line().split()))
                except ValueError as error:
                    raise ValueError(f"Invalid solver field heat flux: {error}") from error
                if len(vector) != 3 or not all(map(math.isfinite, vector)):
                    raise ValueError("Invalid solver field heat flux vector.")
                if encoded is not None:
                    _check_fourier_flux(cell_id, vector, encoded, axes, shape, values, conductivity)
                if centroids is not None:
                    offset = 3 * cell_id
                    cell_row((cell_id, *centroids[offset:offset + 3], *vector))
            if src.read(1):
                raise ValueError("Unexpected trailing data in box solver field.")
        # Each validated uniform-grid tetrahedron has the same nominal
        # volume, and the integral of a P1 field over it is that volume
        # times the mean of its four vertex values. A vertex's weight is
        # therefore its incidence, not one vote per mesh node.
        low, high = min(values), max(values)
        span = high - low
        average = low
        if span:
            fraction = math.fsum((v - low) / span * (weight / (4 * cells))
                                 for v, weight in zip(values, incidence, strict=True))
            average = min(high, low + span * min(1.0, fraction))
        field.source_digest = {"bytes": size, "sha256": digest.hexdigest()}
        field.volume_average_kelvin = average
        return field


def temperature_limits(low, high, digits=7):
    """Keep compact labels unless rounding hides a nonzero temperature span."""
    labels = f"{low:.{digits}g}", f"{high:.{digits}g}"
    if low != high:
        while labels[0] == labels[1] and digits < 17:
            digits += 1
            labels = f"{low:.{digits}g}", f"{high:.{digits}g}"
    return labels


def temperature_readout(value, low, high, digits):
    """Keep a computed nonuniform field from reading as one rounded value."""
    if low != high and format(low, f".{digits}g") == format(high, f".{digits}g"):
        return repr(value)
    return format(value, f".{digits}g")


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
    probe_available = Signal(bool)

    def __init__(self):
        super().__init__()
        self.field = None
        self.palette_colors = colors()
        self.image = QImage()
        self.normal = 2
        self.level = 0
        self.selected = None
        self.fill_plot = False
        self.field_limits = None
        self.reference_scale = None
        self.clipped_low = self.clipped_high = 0
        self.setMinimumSize(260, 230)
        self.setAccessibleName("Temperature field")
        self.probe_help = ("Click a node or press Enter to probe. Use arrow keys to move "
                           "and the Copy shortcut to copy it.")
        self.setAccessibleDescription(self.probe_help)

    def set_field(self, field):
        self.field = field
        self.setFocusPolicy(Qt.FocusPolicy.StrongFocus if field is not None else Qt.FocusPolicy.NoFocus)
        self.selected = None
        self.probe_available.emit(False)
        self.field_limits = (min(field.values), max(field.values)) if field is not None else None
        self._update_temperature_scale()
        self.update()

    def _update_temperature_scale(self):
        limits = ""
        if self.field_limits is not None:
            self.low, self.high = self.reference_scale or self.field_limits
            mode = "Locked reference" if self.reference_scale else "Temperature scale"
            limits = f"{mode}: {self.low!r} to {self.high!r} K."
        self.setToolTip(limits)
        self.setAccessibleDescription(" ".join(filter(None, (self.probe_help, limits))))

    def render_reference_scale(self, enabled):
        if enabled and self.field_limits is not None and self.field_limits[0] < self.field_limits[1]:
            self.reference_scale = self.field_limits
        elif not enabled:
            self.reference_scale = None
        self._update_temperature_scale()
        if self.field is not None:
            self._render_plane()
        self.update()

    def legend_labels(self, available_width, measure):
        low, high = temperature_limits(self.low, self.high)
        if self.low == self.high:
            return (f"{low} K",)
        labels = f"{low} K", f"{high} K"
        if sum(map(measure, labels)) + 12 <= available_width:
            return labels
        # A narrow plot cannot always fit two round-trip numbers without
        # overlap. The tooltip and accessible description retain both limits.
        return (f"ΔT {self.high-self.low:.4g} K",)

    def set_plane(self, normal, level):
        self.normal, self.level = normal, level
        self.selected = None
        self.probe_available.emit(False)
        if self.field is not None:
            self._render_plane()
        else:
            self.clipped_low = self.clipped_high = 0
            self.image = QImage()
        self.update()

    def _render_plane(self):
        self.u, self.v = [axis for axis in range(3) if axis != self.normal]
        self.w = len(self.field.axes[self.u])
        self.h = len(self.field.axes[self.v])
        self.image = QImage(self.w, self.h, QImage.Format.Format_RGB32)
        index = [0, 0, 0]
        index[self.normal] = self.level
        span = self.high - self.low
        self.clipped_low = self.clipped_high = 0
        for j in range(self.h):
            index[self.v] = j
            for i in range(self.w):
                index[self.u] = i
                temperature = self.field.value(index)
                if temperature < self.low:
                    color = 0
                    self.clipped_low += 1
                elif temperature > self.high:
                    color = 255
                    self.clipped_high += 1
                else:
                    color = round(255 * ((temperature - self.low) / span if span else 0.5))
                self.image.setPixelColor(i, self.h - 1 - j, self.palette_colors[color])

    def clip_label(self):
        return f"{self.clipped_low} below, {self.clipped_high} above"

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

    def report_image(self, *, provenance=None, caption=None):
        """Render the accepted slice on a fixed white canvas for reports."""
        if self.field is None or self.image.isNull():
            raise ValueError("No accepted temperature slice to export.")
        figure = QImage(1200, 800, QImage.Format.Format_RGB32)
        figure.fill(QColor("white"))
        axis, across, up = ("XYZ"[i] for i in (self.normal, self.u, self.v))
        plane = f"{across}{up} at {axis}={self.field.axes[self.normal][self.level]!r} m"
        dx, dy = (self.field.axes[i][-1] for i in (self.u, self.v))
        geometry = "Not to scale" if self.fill_plot else "Physical aspect ratio"
        space = QRectF(110, 132, 980, 490)
        if self.fill_plot:
            plot = space
        else:
            # Divide the shorter physical side by the longer one first,
            # avoiding huge intermediate pixels/metre for small boxes.
            raw_w, raw_h = (1., dy / dx) if dx >= dy else (dx / dy, 1.)
            scale = min(space.width() / raw_w if raw_w else math.inf,
                        space.height() / raw_h if raw_h else math.inf)
            width, height = raw_w * scale, raw_h * scale
            if min(width, height) < 1:
                raise ValueError("Slice is thinner than one pixel at physical scale; enable Fill plot first.")
            plot = QRectF(space.center().x() - width / 2, space.center().y() - height / 2, width, height)
        figure.setText("Slice", plane)
        figure.setText("Geometry", geometry)
        figure.setText("Limits (K)", f"{self.low!r},{self.high!r}")
        figure.setText("Plot rectangle", ",".join(str(v) for v in plot.getRect()))
        figure.setText("Scale mode", "Locked to reference" if self.reference_scale else "Full field")
        figure.setText("Clipped nodes", self.clip_label())
        figure.setText("Sampling", "Solved nodes; nearest-neighbor display; " +
                       ("locked reference scale." if self.reference_scale else "full-field temperature scale."))
        if provenance is not None:
            for key, value in provenance.items():
                figure.setText(key, value)
        scale_note = ("Locked reference scale · clipped nodes: " + self.clip_label() +
                      " (end colors)" if self.reference_scale else
                      "Solved nodal values  |  Temperature scale covers the full field")
        painter = QPainter(figure)
        try:
            painter.setPen(QColor("#172c40"))
            centered = Qt.AlignmentFlag.AlignCenter
            title = QFont()
            title.setPixelSize(34)
            title.setBold(True)
            painter.setFont(title)
            painter.drawText(QRectF(40, 26, 1120, 48), centered, "Temperature slice")
            detail = QFont()
            detail.setPixelSize(22)
            painter.setFont(detail)
            painter.drawText(QRectF(40, 78, 1120, 32), centered, plane)
            if caption:
                caption_font = QFont(detail)
                caption_font.setPixelSize(15)
                painter.setFont(caption_font)
                # Keep essential state and model identifier at the left of
                # the caption. Long IDs are elided visually, never in metadata.
                visible = painter.fontMetrics().elidedText(
                    caption, Qt.TextElideMode.ElideRight, 1120)
                painter.drawText(QRectF(40, 108, 1120, 21), centered, visible)
                painter.setFont(detail)
            painter.drawImage(plot, self.image, QRectF(.5, .5, self.w - 1, self.h - 1))
            painter.drawRect(plot)
            painter.drawText(QRectF(90, 626, 1020, 31), centered,
                             f"{across}: 0 to {dx:.8g} m  |  {up}: 0 to {dy:.8g} m  |  {geometry}")
            legend = QRectF(190, 679, 820, 20)
            if self.low == self.high:
                painter.fillRect(legend, self.palette_colors[128])
            else:
                gradient = QLinearGradient(legend.topLeft(), legend.topRight())
                for i, rgb in enumerate(STOPS):
                    gradient.setColorAt(i / (len(STOPS) - 1), QColor(*rgb))
                painter.fillRect(legend, gradient)
            lo, hi = temperature_limits(self.low, self.high, digits=8)
            limits = QRectF(190, 705, 820, 32)
            if self.low == self.high:
                painter.drawText(limits, centered, f"{lo} K")
            else:
                painter.drawText(limits, Qt.AlignmentFlag.AlignLeft, f"{lo} K")
                painter.drawText(limits, Qt.AlignmentFlag.AlignRight, f"{hi} K")
            painter.drawText(QRectF(60, 753, 1080, 28), centered,
                             scale_note)
        finally:
            painter.end()
        return figure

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
        else:
            gradient = QLinearGradient(legend.topLeft(), legend.topRight())
            for i, rgb in enumerate(STOPS):
                gradient.setColorAt(i / (len(STOPS) - 1), QColor(*rgb))
            painter.fillRect(legend, gradient)
        text = self.legend_labels(labels.width(), painter.fontMetrics().horizontalAdvance)
        if len(text) == 2:
            painter.drawText(labels, Qt.AlignmentFlag.AlignLeft, text[0])
            painter.drawText(labels, Qt.AlignmentFlag.AlignRight, text[1])
        else:
            painter.drawText(labels, Qt.AlignmentFlag.AlignHCenter, text[0])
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
        if event.matches(QKeySequence.StandardKey.Copy) and self.copy_selected_node():
            event.accept()
            return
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

    def _node_values(self, i, j):
        index = [0, 0, 0]
        index[self.normal], index[self.u], index[self.v] = self.level, i, j
        xyz = tuple(axis[node] for axis, node in zip(self.field.axes, index, strict=True))
        return (*xyz, self.field.value(index))

    def copy_selected_node(self):
        if self.field is None or self.selected is None:
            return False
        # Match the four numeric fields and round-trip float spelling of slice CSV.
        QApplication.clipboard().setText(",".join(map(str, self._node_values(*self.selected))))
        return True

    def probe_node(self, i, j):
        x, y, z, temperature = self._node_values(i, j)
        self.selected = i, j
        reading = temperature_readout(temperature, *self.field_limits, digits=10)
        self.probed.emit(f"({x:.7g}, {y:.7g}, {z:.7g}) m    {reading} K")
        self.probe_available.emit(True)
        self.update()


class FieldView(QWidget):
    _SLICE_MEAN_CACHE_SIZE = 32

    def __init__(self):
        super().__init__()
        self._slice_means = OrderedDict()
        self._comparison = None
        self.canvas = SliceCanvas()
        self.plane = QComboBox()
        self.plane.addItems(["YZ", "XZ", "XY"])
        self.plane.setCurrentIndex(2)
        self.slider = QSlider(Qt.Orientation.Horizontal)
        self.position = QLabel()
        self.slice_mean = QLabel()
        self.slice_mean.setTextInteractionFlags(Qt.TextInteractionFlag.TextSelectableByMouse |
                                                Qt.TextInteractionFlag.TextSelectableByKeyboard)
        self.slice_mean.setAccessibleName("Slice area-average temperature")
        self.slice_mean.setToolTip("Area-weighted temperature of this solved plane, not the mean of its nodes.")
        self.probe = QLabel()
        self.probe.setTextInteractionFlags(Qt.TextInteractionFlag.TextSelectableByMouse |
                                           Qt.TextInteractionFlag.TextSelectableByKeyboard)
        self.fill_plot = QCheckBox("Fill plot (not to scale)")
        self.fill_plot.setToolTip("Stretch only the display to probe a thin slice. Geometry is not to scale.")
        self.lock_scale = QCheckBox("Lock temperature colors")
        self.lock_scale.setToolTip("Use this result’s full-field limits for the next solve in this project.")
        self.scale_note = QLabel()
        self.scale_note.setWordWrap(True)
        self.track_probe = QCheckBox("Track probe across parallel slices")
        self.track_probe.setToolTip("Keep the same in-plane node and read its temperature on the next slice.")
        self.copy_probe = QPushButton("Copy node CSV")
        self.copy_probe.setToolTip("Copy the selected solved node: x_m,y_m,z_m,temperature_K, at full precision.")
        self.copy_probe.clicked.connect(self.canvas.copy_selected_node)
        self.canvas.probe_available.connect(self.copy_probe.setEnabled)
        controls = QHBoxLayout()
        controls.addWidget(QLabel("Slice"))
        controls.addWidget(self.plane)
        controls.addWidget(self.slider, 1)
        controls.addWidget(self.position)
        controls.addWidget(self.fill_plot)
        layout = QVBoxLayout(self)
        layout.addLayout(controls)
        layout.addWidget(self.slice_mean)
        layout.addWidget(self.lock_scale)
        layout.addWidget(self.scale_note)
        layout.addWidget(self.canvas, 1)
        probe_controls = QHBoxLayout()
        probe_controls.addWidget(self.track_probe)
        probe_controls.addStretch()
        probe_controls.addWidget(self.copy_probe)
        layout.addLayout(probe_controls)
        layout.addWidget(self.probe)
        self.canvas.probed.connect(self.probe.setText)
        self.fill_plot.toggled.connect(self.canvas.set_fill_plot)
        self.lock_scale.toggled.connect(self._lock_changed)
        self.plane.currentIndexChanged.connect(self._plane_changed)
        self.slider.valueChanged.connect(self._slice_changed)
        self.set_field(None)

    def set_field(self, field, *, remember_comparison=False):
        # A re-solve can preserve geometry but change every temperature.
        self._slice_means.clear()
        previous = self.canvas.field
        same_grid = field is not None and previous is not None and field.axes == previous.axes
        selected = self.canvas.selected if same_grid else None
        comparison = self._comparison
        if field is not None or not remember_comparison:
            self._comparison = None
        elif previous is not None:
            # Remember only coordinates and indices, not a stale field or probe value.
            self._comparison = (previous.axes, self.canvas.normal, self.canvas.level,
                                self.canvas.selected if self.track_probe.isChecked() else None)
        restore = field is not None and not same_grid and comparison is not None and field.axes == comparison[0]
        self.canvas.set_field(field)
        self.plane.setEnabled(field is not None)
        self.slider.setEnabled(field is not None)
        self.fill_plot.setEnabled(field is not None)
        self.track_probe.setEnabled(field is not None)
        self._scale_controls()
        if restore:
            _, axis, level, tracked = comparison
            plane_blocked = self.plane.blockSignals(True)
            slider_blocked = self.slider.blockSignals(True)
            try:
                self.plane.setCurrentIndex(axis)
                self.slider.setRange(0, len(field.axes[axis]) - 1)
                self.slider.setValue(level)
            finally:
                self.slider.blockSignals(slider_blocked)
                self.plane.blockSignals(plane_blocked)
            self._slice_changed()
            if tracked is not None and self.track_probe.isChecked():
                self.canvas.probe_node(*tracked)
        elif same_grid:
            # Keep the comparison plane and probe, but read the new field.
            self._slice_changed()
            if selected is not None:
                self.canvas.probe_node(*selected)
        else:
            self._plane_changed()

    def _scale_controls(self):
        limits = self.canvas.field_limits
        self.lock_scale.setEnabled(self.lock_scale.isChecked() or
                                   (limits is not None and limits[0] < limits[1]))
        locked = self.canvas.reference_scale
        self.scale_note.setVisible(locked is not None)
        if locked is not None:
            low, high = temperature_limits(*locked)
            details = (" · nodes at end colors: " + self.canvas.clip_label()
                       if self.canvas.field is not None else " · waiting for next solved field")
            self.scale_note.setText(f"Locked reference: {low} to {high} K{details}")
        else:
            self.scale_note.clear()

    def _lock_changed(self, enabled):
        self.canvas.render_reference_scale(enabled)
        self._scale_controls()

    def reset_reference_scale(self):
        self.lock_scale.setChecked(False)

    def probe_extremum(self, *, hottest):
        """Find a global solved node while retaining the user's plane orientation."""
        field = self.canvas.field
        if field is None:
            return
        # array.index chooses the first solved node in x-fastest VTK order for ties.
        low, high = self.canvas.field_limits
        node = field.values.index(high if hottest else low)
        sx, sy, _ = map(len, field.axes)
        index = (node % sx, (node // sx) % sy, node // (sx * sy))
        normal = self.plane.currentIndex()
        across, up = (axis for axis in range(3) if axis != normal)
        self.slider.setValue(index[normal])
        # Deliberately select after the slider update, which can preserve
        # a previous tracked node. Same-slice jumps still select the new node.
        self.canvas.probe_node(index[across], index[up])
        self.canvas.setFocus(Qt.FocusReason.OtherFocusReason)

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
        field = self.canvas.field
        selected = (self.canvas.selected if field is not None and self.track_probe.isChecked()
                    and axis == self.canvas.normal else None)
        self.canvas.set_plane(axis, index)
        self._scale_controls()
        self.position.setText(f"{'XYZ'[axis]} = {field.axes[axis][index]:.7g} m" if field else "")
        self.slice_mean.setVisible(field is not None)
        if field is None:
            self.slice_mean.clear()
        else:
            key = (axis, index)
            if key not in self._slice_means:
                self._slice_means[key] = field.slice_area_average(axis, index)
                if len(self._slice_means) > self._SLICE_MEAN_CACHE_SIZE:
                    self._slice_means.popitem(last=False)
            else:
                self._slice_means.move_to_end(key)
            mean = self._slice_means[key]
            text = temperature_readout(mean, *self.canvas.field_limits, digits=12)
            self.slice_mean.setText(f"Slice area-average: {text} K")
        if selected is not None:
            self.canvas.probe_node(*selected)
        else:
            self.probe.setText("Click a node or focus the field and press Enter. Use arrows to move." if field else "")
