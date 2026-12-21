"""Independent P1 work-integral reciprocity for native steady thermal boxes."""
import argparse
from collections import Counter
from itertools import combinations
import json
import math
from pathlib import Path
import tempfile

from verify_thermal_project import near, require, solve, tetrahedron_volume


LENGTHS = (0.52, 0.37, 0.21)
FILMS = (13., 7.)
CHANNELS = ("uniform_source", "inward_ymin", "ambient_xmax", "ambient_zmax")
BASE = 300.
LIMIT = 2e-8


def fixture(grid, anisotropic, preconditioner, channel, *, reverse_neumann=False):
    x, y, z = LENGTHS
    drive = [int(i == channel) for i in range(4)]
    mat = ("anisotropic 3.5 2.7 1.6 -0.47 0.31 -0.19" if anisotropic else "isotropic 2.5")
    dims, n = " ".join(map(str, LENGTHS)), " ".join(map(str, grid))
    h1, h2 = FILMS
    sign = 1 if reverse_neumann else -1
    return f"""TOXAL_PROJECT {2 if anisotropic else 1}
project reciprocity_box
geometry box box {dims}
mesh grid box structured_tet {n}
material solid {mat}
study steady steady_heat grid solid
source steady {drive[0]/(x*y*z)}
solver steady cg {preconditioner} 3000 1e-13 1e-14
boundary steady box xmin temperature {BASE}
boundary steady box ymin outward_flux {sign*drive[1]/(x*z)}
boundary steady box xmax convection {h1} {BASE + drive[2]/(h1*y*z)}
boundary steady box zmax convection {h2} {BASE + drive[3]/(h2*x*y)}
end
"""


def integral_support(points, tets):
    """Construct integration weights from actual exported coordinates and triangles."""
    volume, surfaces = [0.] * len(points), [[0.] * len(points) for _ in range(3)]
    faces = Counter()
    for cell in tets:
        dv = tetrahedron_volume(points, cell)
        require(math.isfinite(dv) and dv > 0, "Degenerate tetrahedron")
        for i in cell:
            volume[i] += dv / 4
        faces.update(tuple(sorted(face)) for face in combinations(cell, 3))
    x, y, z = LENGTHS
    sides = ((1, 0., x*z), (0, x, y*z), (2, z, x*y))
    for face, count in faces.items():
        require(count in (1, 2), "Unexpected face incidence")
        if count != 1:
            continue
        p, q, r = (points[i] for i in face)
        for weights, (normal, plane, area) in zip(surfaces, sides):
            if p[normal] == q[normal] == r[normal] == plane:
                u, v = [i for i in range(3) if i != normal]
                da = abs((q[u]-p[u])*(r[v]-p[v]) - (q[v]-p[v])*(r[u]-p[u])) / 2
                require(da > 0, "Degenerate boundary triangle")
                for i in face:
                    weights[i] += da / (3 * area)
    weights = [[v/(x*y*z) for v in volume], *surfaces]
    for row in weights:
        near(math.fsum(row), 1., 1e-12, "Unit integral of constant temperature")
    return weights


def check_symmetry(matrix):
    error = max(abs(matrix[i][j] - matrix[j][i]) for i, j in combinations(range(4), 2))
    near(error, 0., LIMIT, "Cross-load thermal reciprocity (K/W)")
    return error


def collect(runner, work, grid, tensor, preconditioner, *, reversed_sign=False):
    fields, balances, iterations = [], [], []
    reference = None
    for j in range(-1, len(CHANNELS)):
        path, vtk = work/"study.toxal", work/"field.vtk"
        path.write_text(fixture(grid, tensor, preconditioner, j, reverse_neumann=reversed_sign),
                        encoding="ascii")
        summary, mesh = solve(runner, path, vtk)
        points, tets, temperatures, _ = mesh
        if reference is None:
            reference = (points, tets)
            weights = integral_support(points, tets)
        require(reference == (points, tets), "Fixture changed mesh between loads")
        fields.append(temperatures)
        balances.append(summary["balance_defect_W"])
        iterations.append(int(summary["iterations"]))
    near(max(abs(t-BASE) for t in fields[0]), 0., LIMIT, "Uniform zero-load control")
    for b in balances:
        near(b, 0., LIMIT, "Global signed heat balance")
    excursions = [[b-a for a, b in zip(fields[0], t)] for t in fields[1:]]
    matrix = [[math.fsum(w*t for w, t in zip(row, delta)) for delta in excursions] for row in weights]
    if not reversed_sign:
        require(all(matrix[i][i] > 0 for i in range(4)), "Each positive load must have positive self-response")
    return dict(grid=grid, anisotropic=tensor, preconditioner=preconditioner, iterations=iterations,
                nodes=len(reference[0]), tetrahedra=len(reference[1]),
                maximum_balance_defect_W=max(map(abs, balances)), response_K_per_W=matrix)


def run(runner, work):
    rows = []
    for grid in ((3, 2, 2), (9, 6, 4)):
        for tensor in (False, True):
            for pc in ("none", "jacobi", "ic0"):
                row = collect(runner, work, grid, tensor, pc)
                row["antisymmetric_error_K_per_W"] = check_symmetry(row["response_K_per_W"])
                rows.append(row)
    negative = collect(runner, work, (9, 6, 4), True, "ic0", reversed_sign=True)
    m = negative["response_K_per_W"]
    negative["antisymmetric_error_K_per_W"] = max(abs(m[i][j]-m[j][i])
                                                  for i, j in combinations(range(4), 2))
    require(negative["antisymmetric_error_K_per_W"] > 0.1, "Wrong Neumann sign is too weak a control")
    try:
        check_symmetry(m)
    except AssertionError:
        negative["rejected"] = True
    else:
        raise AssertionError("Wrong Neumann sign escaped the reciprocity gate")
    return {"channels": CHANNELS, "tolerance_K_per_W": LIMIT, "runs": rows,
            "wrong_sign_control": negative, "native_solves": 5*(len(rows)+1)}


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("runner", type=Path)
    args = p.parse_args()
    with tempfile.TemporaryDirectory() as d:
        print(json.dumps(run(args.runner.resolve(), Path(d)), indent=2, allow_nan=False))
