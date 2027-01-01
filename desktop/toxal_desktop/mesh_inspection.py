"""Decoder for the installed runner's read-only TOXAL_MESH 1 report."""
from dataclasses import dataclass
import math
import re

from .process_capture import MESH_STDOUT_LIMIT


_FIELDS = {
    "nodes", "tetrahedra", "exterior_faces", "bounds_min", "bounds_max",
    "volume", "minimum_mean_ratio", "minimum_dihedral_degrees", "worst_tetrahedron",
}


_REAL_TOKEN = re.compile(r"[+-]?(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[eE][+-]?[0-9]+)?")


def _uint(token):
    if len(token) > 20 or not token.isascii() or not token.isdecimal():
        raise ValueError("Invalid mesh inspection count or tag.")
    return int(token)


def _reals(text, count):
    tokens = text.split()
    if len(tokens) != count:
        raise ValueError("Invalid mesh inspection geometry record.")
    if not all(map(_REAL_TOKEN.fullmatch, tokens)):
        raise ValueError("Invalid mesh inspection numeric token.")
    values = tuple(map(float, tokens))
    if not all(map(math.isfinite, values)):
        raise ValueError("Nonfinite mesh inspection geometry.")
    return values


@dataclass(frozen=True)
class PhysicalGroup:
    dimension: int
    tag: int
    count: int
    name: str


@dataclass(frozen=True)
class MeshInspection:
    nodes: int
    tetrahedra: int
    exterior_faces: int
    bounds_min: tuple[float, ...]
    bounds_max: tuple[float, ...]
    volume: float
    minimum_mean_ratio: float
    minimum_dihedral_degrees: float
    worst_tetrahedron: int
    groups: tuple[PhysicalGroup, ...]

    @classmethod
    def read(cls, response):
        if len(response) > MESH_STDOUT_LIMIT:
            raise ValueError("Mesh inspection response is too large.")
        lines = response.decode("ascii").splitlines()
        if not lines or lines[0] != "TOXAL_MESH 1":
            raise ValueError("Unsupported mesh inspection response.")
        fields = {}
        groups = []
        totals = {2: 0, 3: 0}
        previous = (0, 0)
        for line in lines[1:]:
            key, separator, value = line.partition(" ")
            if not separator:
                raise ValueError("Invalid mesh inspection record.")
            if key == "group":
                parts = value.split()
                if len(parts) != 4:
                    raise ValueError("Invalid mesh inspection group.")
                dimension, tag, count = map(_uint, parts[:3])
                if (dimension not in totals or (dimension, tag) <= previous or
                        not count or (tag == 0 and parts[3] != "-")):
                    raise ValueError("Invalid or duplicate mesh inspection group.")
                name = ""
                if parts[3] != "-":
                    if len(parts[3]) % 2 or not re.fullmatch(r"[0-9a-f]+", parts[3]):
                        raise ValueError("Invalid mesh inspection group encoding.")
                    name = bytes.fromhex(parts[3]).decode("utf-8", "backslashreplace")
                groups.append(PhysicalGroup(dimension, tag, count, name))
                totals[dimension] += count
                previous = (dimension, tag)
            elif key not in _FIELDS or key in fields or groups:
                raise ValueError("Unknown, duplicate or out-of-order mesh inspection record.")
            else:
                fields[key] = value
        if fields.keys() != _FIELDS:
            raise ValueError("Incomplete mesh inspection response.")
        n = _uint(fields["nodes"])
        t = _uint(fields["tetrahedra"])
        faces = _uint(fields["exterior_faces"])
        low = _reals(fields["bounds_min"], 3)
        high = _reals(fields["bounds_max"], 3)
        volume, = _reals(fields["volume"], 1)
        ratio, = _reals(fields["minimum_mean_ratio"], 1)
        angle, = _reals(fields["minimum_dihedral_degrees"], 1)
        worst = _uint(fields["worst_tetrahedron"])
        if (n < 4 or not t or faces > t * 4 or totals != {2: faces, 3: t} or
                worst >= t or any(a >= b for a, b in zip(low, high)) or volume <= 0 or
                not 0 <= ratio <= 1 or not 0 <= angle <= 180):
            raise ValueError("Inconsistent mesh inspection geometry or group counts.")
        return cls(n, t, faces, low, high, volume, ratio, angle, worst, tuple(groups))

    def describe(self, filename):
        def xyz(point):
            return ", ".join(format(value, ".8g") for value in point)
        lines = [
            f"{filename} · Inspection only (not part of this thermal project)",
            f"{self.nodes:,} nodes · {self.tetrahedra:,} tetrahedra · {self.exterior_faces:,} exterior faces",
            f"Bounds: ({xyz(self.bounds_min)}) to ({xyz(self.bounds_max)}) · source units",
            f"Volume: {self.volume:.8g} source units³",
            f"Minimum mean ratio: {self.minimum_mean_ratio:.6g}; "
            f"minimum dihedral angle: {self.minimum_dihedral_degrees:.6g}°; "
            f"worst tetrahedron: {self.worst_tetrahedron:,} (zero based)",
        ]
        for group in self.groups[:200]:
            kind = "Surface" if group.dimension == 2 else "Volume"
            name = "Unassigned" if group.tag == 0 else group.name or "Unnamed"
            name = "".join(c if c.isprintable() else f"\\x{ord(c):02x}" for c in name)
            lines.append(f"{kind} {group.tag} · {name[:256]} · {group.count:,} elements")
        if len(self.groups) > 200:
            lines.append(f"Showing 200 of {len(self.groups):,} physical groups.")
        return "\n".join(lines)
