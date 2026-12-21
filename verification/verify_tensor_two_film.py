"""Analytic all-free two-film box with signed lateral flow from tensor coupling."""

import argparse
import itertools
import json
import math
from pathlib import Path
import tempfile

from verify_thermal_project import near, require, solve


LENGTHS = (0.5, 0.375, 0.25)
K = ((2., .5, -.25), (.5, 3., .375), (-.25, .375, 4.))
FILMS = (8., 16.)
REFERENCE = 320.
GRIDS = ((2, 3, 4), (5, 4, 3))
SLOPES = (-32., 32., -(2**-17), 2**-17)


def case(runner, work, axis, slope, divisions, *, reverse_tensor=False):
    q = tuple(-K[row][axis] * slope for row in range(3))
    k = (2., 3., 4., -.5 if reverse_tensor else .5, -.25, .375)
    faces = []
    caps = []
    for i, name in enumerate("xyz"):
        for side, sign, coord in (("min", -1, 0.), ("max", 1, LENGTHS[i])):
            outward = sign * q[i]
            if i == axis:
                h = FILMS[0] if sign == -1 else FILMS[1]
                ambient = REFERENCE + slope * coord - outward / h
                condition = f"convection {h} {ambient:.17g}"
                caps.append(outward * math.prod(l for j, l in enumerate(LENGTHS) if j != i))
            else:
                condition = f"outward_flux {outward:.17g}"
            faces.append(f"boundary steady box {name}{side} {condition}")
    project = work / "tensor_two_film.toxal"
    vtk = work / "tensor_two_film.vtk"
    project.write_text("\n".join((
        "TOXAL_PROJECT 2", "project tensor-two-film",
        "geometry box box " + " ".join(map(str, LENGTHS)),
        "mesh grid box structured_tet " + " ".join(map(str, divisions)),
        "material solid anisotropic " + " ".join(map(str, k)),
        "study steady steady_heat grid solid", "source steady 0",
        "solver steady cg ic0 3000 1e-13 1e-14", *faces, "end", "",
    )), encoding="ascii")
    m, (points, cells, temperatures, flux) = solve(runner, project, vtk)
    for key in ("generated_W", "fixed_out_W", "neumann_out_W", "convection_out_W", "balance_defect_W"):
        near(m[key], 0., 3e-8, key)
    require(len(temperatures) == math.prod(n+1 for n in divisions), "Wrong node count")
    require(len(flux) == 6 * math.prod(divisions), "Wrong tetrahedron count")
    measured_caps = film_powers(points, cells, temperatures, axis, slope, q[axis])
    return {
        "axis": "xyz"[axis], "divisions": divisions, "slope_K_m": slope,
        "expected_flux_W_m2": q, "expected_film_powers_W": caps,
        "film_powers_W": measured_caps, "max_film_error_W": max(abs(a-b) for a,b in zip(measured_caps, caps)),
        "max_temperature_error_K": max(abs(t - (REFERENCE + slope * p[axis]))
                                       for p, t in zip(points, temperatures)),
        "max_vector_flux_error_W_m2": max(math.dist(v, q) for v in flux),
        "balance_defect_W": m["balance_defect_W"],
    }


def film_powers(points, cells, temperatures, axis, slope, axial_flux):
    # An independent boundary triangle integral of h*(T-T_ambient).
    # Every qualifying face uses the mean of its three linear nodal values.
    tangents = [i for i in range(3) if i != axis]
    result = []
    for sign, coord, h in zip((-1, 1), (0., LENGTHS[axis]), FILMS):
        u, v = tangents
        ambient = REFERENCE + slope * coord - sign * axial_flux / h
        terms, areas, seen = [], [], set()
        for cell in cells:
            face = tuple(sorted(i for i in cell if abs(points[i][axis] - coord) < 1e-12))
            if len(face) != 3:
                continue
            require(face not in seen, "Repeated exterior triangle")
            seen.add(face)
            a, b, c = (points[i] for i in face)
            area = .5 * abs((b[u]-a[u])*(c[v]-a[v]) - (c[u]-a[u])*(b[v]-a[v]))
            areas.append(area)
            terms.append((h*area/3) * math.fsum(temperatures[i]-ambient for i in face))
        near(math.fsum(areas), LENGTHS[u]*LENGTHS[v], 1e-12, "Tiled cap area")
        result.append(math.fsum(terms))
    return result


def run(runner, work):
    rows = [case(runner, work, axis, slope, grid)
            for axis, slope, grid in itertools.product(range(3), SLOPES, GRIDS)]
    for row in rows:
        near(row["max_temperature_error_K"], 0., 3e-9, "Analytic temperature field")
        near(row["max_vector_flux_error_W_m2"], 0., 3e-8, "Analytic vector heat flux")
        near(row["max_film_error_W"], 0., 3e-9, "Individual outward film powers")
    control = case(runner, work, 0, 32., GRIDS[0], reverse_tensor=True)
    require(control["max_temperature_error_K"] > .2, "Wrong tensor orientation escaped")
    require(control["max_vector_flux_error_W_m2"] > 1., "Wrong vector flux escaped")
    require(control["max_film_error_W"] > .1, "Wrong individual cap powers escaped")
    return {"rows": rows, "reversed_tensor_cross_term_control": control}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("runner", type=Path)
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as work:
        print(json.dumps(run(args.runner.resolve(), Path(work)), indent=2, sort_keys=True))
