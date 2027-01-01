"""Headless functional preflight for a trusted installed thermal runner."""
from __future__ import annotations

from dataclasses import dataclass
import hashlib
import math
import os
from pathlib import Path
import subprocess
import tempfile


_TIMEOUT_SECONDS = 15
_RESULT_CAP = 4096
_FIELD_CAP = 1024 * 1024
_KEYS = (
    "project", "study", "nodes", "tetrahedra", "iterations", "initial_residual", "residual",
    "min_K", "max_K", "generated_W", "neumann_out_W", "convection_out_W", "fixed_out_W",
    "balance_defect_W", "max_free_residual_W",
)


@dataclass(frozen=True)
class Wall:
    name: str
    dimensions: tuple[float, float, float]
    grid: tuple[int, int, int]
    conductivity: float
    film: float
    inlet: float
    ambient: float

    def fixture(self):
        return f"""TOXAL_PROJECT 1
project {self.name}
geometry wall box {' '.join(map(str, self.dimensions))}
mesh tets wall structured_tet {' '.join(map(str, self.grid))}
material homogeneous isotropic {self.conductivity}
study steady steady_heat tets homogeneous
source steady 0
solver steady cg jacobi 2000 1e-13 1e-14
boundary steady wall xmin temperature {self.inlet}
boundary steady wall xmax convection {self.film} {self.ambient}
end
"""

    @property
    def nodes(self):
        return math.prod(n + 1 for n in self.grid)

    @property
    def cells(self):
        return 6 * math.prod(self.grid)

    @property
    def flux(self):
        return (self.inlet - self.ambient) / (self.dimensions[0] / self.conductivity + 1 / self.film)


_WALLS = (
    Wall("install-hot-wall", (0.5, 0.5, 0.5), (4, 2, 2), 2, 12, 400, 300),
    Wall("install-cool-wall", (0.25, 0.4, 0.2), (3, 2, 1), 3, 8, 290, 350),
)


def _require(condition, description):
    if not condition:
        raise ValueError(description)


def _near(value, reference, tolerance, description):
    _require(math.isfinite(value) and abs(value - reference) <= tolerance, description)


def _fingerprint(path):
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def _bounded(path, cap):
    _require(path.is_file() and not path.is_symlink(), "Missing or indirect smoke artifact.")
    with path.open("rb") as stream:
        value = stream.read(cap + 1)
    _require(len(value) <= cap, "Oversized smoke artifact.")
    return value


def _parse_summary(payload, case):
    lines = payload.decode("ascii").splitlines()
    _require(len(lines) == len(_KEYS) + 1 and lines[0] == "TOXAL_RESULT 1",
             "Unsupported solver result summary.")
    data = {}
    for key, line in zip(_KEYS, lines[1:]):
        fields = line.split()
        _require(len(fields) == 2 and fields[0] == key, "Unexpected solver summary record.")
        raw = fields[1]
        if key in ("project", "study"):
            data[key] = raw
        elif key in ("nodes", "tetrahedra", "iterations"):
            _require(raw.isascii() and raw.isdecimal() and len(raw) <= 10, "Invalid summary count.")
            data[key] = int(raw)
        else:
            data[key] = float(raw)
            _require(math.isfinite(data[key]), "Nonfinite solver summary.")
    _require(data["project"] == case.name and data["study"] == "steady", "Wrong solver study identity.")
    _require(data["nodes"] == case.nodes and data["tetrahedra"] == case.cells, "Wrong solver mesh counts.")
    _require(0 < data["iterations"] <= 2000, "Invalid solver iteration count.")
    for key in ("initial_residual", "residual", "max_free_residual_W"):
        _require(data[key] >= 0, "Negative solver residual.")
    _require(data["initial_residual"] > 0 and data["residual"] <= 1e-7
             and data["max_free_residual_W"] <= 1e-7, "Solver residual acceptance failed.")
    q = case.flux
    cold = case.ambient + q / case.film
    power = q * case.dimensions[1] * case.dimensions[2]
    for key, reference in (
        ("min_K", min(cold, case.inlet)), ("max_K", max(cold, case.inlet)),
        ("generated_W", 0), ("neumann_out_W", 0), ("convection_out_W", power),
        ("fixed_out_W", -power), ("balance_defect_W", 0),
    ):
        _near(data[key], reference, 2e-8, "Analytical wall summary mismatch: " + key)
    return data


def _check_field(payload, case):
    # Strictly inspect the specific native P1 legacy VTK output. No general
    # untrusted VTK parser or arbitrary user-model input.
    lines = payload.decode("ascii").splitlines()
    _require(lines[:4] == ["# vtk DataFile Version 3.0", "TOXAL P1 tetrahedral scalar result",
                           "ASCII", "DATASET UNSTRUCTURED_GRID"], "Unexpected VTK header.")
    tokens = iter(" ".join(lines[4:]).split())

    def next_token():
        value = next(tokens, None)
        _require(value is not None, "Truncated VTK field.")
        return value

    def expect(*values):
        for value in values:
            _require(next_token() == str(value), "Unexpected VTK grammar or dimensions.")

    def real():
        value = float(next_token())
        _require(math.isfinite(value), "Nonfinite VTK value.")
        return value

    def integer():
        value = next_token()
        _require(value.isascii() and value.isdecimal() and len(value) <= 10, "Invalid VTK integer.")
        return int(value)

    expect("POINTS", case.nodes, "double")
    points = [tuple(real() for _ in range(3)) for _ in range(case.nodes)]
    # Validate every node against the declared structured coordinate lattice.
    seen = set()
    for point in points:
        indices = tuple(round(x * n / length) for x, n, length in zip(point, case.grid, case.dimensions))
        _require(all(0 <= i <= n for i, n in zip(indices, case.grid)), "Out-of-domain VTK node.")
        for x, i, n, length in zip(point, indices, case.grid, case.dimensions):
            _near(x, i * length / n, 1e-12, "VTK node is off the declared lattice.")
        _require(indices not in seen, "Duplicate VTK node.")
        seen.add(indices)
    expect("CELLS", case.cells, 5 * case.cells)
    connectivity = set()
    volumes = []
    for _ in range(case.cells):
        expect(4)
        indices = tuple(integer() for _ in range(4))
        _require(len(set(indices)) == 4 and all(i < case.nodes for i in indices), "Invalid tetrahedron.")
        identity = tuple(sorted(indices))
        _require(identity not in connectivity, "Duplicate tetrahedron.")
        connectivity.add(identity)
        p, *other = (points[i] for i in indices)
        a, b, c = (tuple(x-y for x,y in zip(p2,p)) for p2 in other)
        volume = abs(a[0]*(b[1]*c[2]-b[2]*c[1])-a[1]*(b[0]*c[2]-b[2]*c[0])+a[2]*(b[0]*c[1]-b[1]*c[0])) / 6
        _require(volume > 0, "Degenerate tetrahedron.")
        volumes.append(volume)
    _near(math.fsum(volumes), math.prod(case.dimensions), 1e-12, "VTK volume mismatch.")
    expect("CELL_TYPES", case.cells)
    for _ in range(case.cells):
        expect(10)
    expect("POINT_DATA", case.nodes, "SCALARS", "temperature", "double", 1, "LOOKUP_TABLE", "default")
    q = case.flux
    for point in points:
        _near(real(), case.inlet-q*point[0]/case.conductivity, 2e-8, "Analytical VTK nodal temperature mismatch.")
    expect("CELL_DATA", case.cells, "SCALARS", "material_id", "int", 1, "LOOKUP_TABLE", "default")
    for _ in range(case.cells):
        integer()
    expect("SCALARS", "heat_generation", "double", 1, "LOOKUP_TABLE", "default")
    for _ in range(case.cells):
        _near(real(), 0, 0, "Unexpected VTK heat generation.")
    expect("VECTORS", "heat_flux", "double")
    for _ in range(case.cells):
        _near(math.dist(tuple(real() for _ in range(3)), (q,0,0)), 0, 1e-6, "Analytical VTK heat flux mismatch.")
    _require(next(tokens, None) is None, "Unexpected trailing VTK data.")


def verify_installed_solver(runner):
    """Run two disposable reference cases; no user project opened or changed."""
    path = Path(runner).expanduser().resolve(strict=True)
    _require(path.is_file(), "The selected runner is not a regular file.")
    before = _fingerprint(path)
    outcomes = []
    with tempfile.TemporaryDirectory(prefix="toxal install smoke ") as temp:
        root = Path(temp)
        for case in _WALLS:
            project, field = root / f"{case.name}.toxal", root / f"{case.name}.vtk"
            project.write_text(case.fixture(), encoding="ascii", newline="\n")
            project_hash = _fingerprint(project)
            stdout, stderr = root / "stdout.txt", root / "stderr.txt"
            with stdout.open("wb") as output, stderr.open("wb") as errors:
                completed = subprocess.run([str(path), "solve", str(project), "--vtk", str(field)],
                                           cwd=root, stdout=output, stderr=errors, stdin=subprocess.DEVNULL,
                                           timeout=_TIMEOUT_SECONDS, check=False,
                                           creationflags=getattr(subprocess, "CREATE_NO_WINDOW", 0))
            _require(completed.returncode == 0, f"Reference solve exited with status {completed.returncode}.")
            _require(_fingerprint(project) == project_hash, "Reference input changed during solve.")
            data = _parse_summary(_bounded(stdout, _RESULT_CAP), case)
            _check_field(_bounded(field, _FIELD_CAP), case)
            outcomes.append(f"{case.name}: {case.nodes} nodes, {case.cells} tets, {data['convection_out_W']:.6g} W")
    _require(_fingerprint(path) == before, "Selected solver changed during functional smoke.")
    return outcomes, before
