"""Check stationary P1 box thermal potentials along independent trial directions."""
import argparse
from collections import Counter
from itertools import combinations
import json
import math
from pathlib import Path
import tempfile

from verify_thermal_project import near, require, solve


DIMENSIONS = (0.5, 0.375, 0.25)
REFERENCE = 300.
TENSORS = {
    "isotropic": ((2.5, 0., 0.), (0., 2.5, 0.), (0., 0., 2.5)),
    "anisotropic": ((3.5, -0.47, 0.31), (-0.47, 2.7, -0.19), (0.31, -0.19, 1.6)),
}
FILMS = ((0, 0.5, 13., 12.), (2, 0.25, 7., -6.))
TOLERANCE = 2e-8  # W K, not a continuum discretization bound


def dot(a, b):
    return math.fsum(x*y for x, y in zip(a, b, strict=True))


def subtract(a, b):
    return tuple(x-y for x, y in zip(a, b, strict=True))


def cross(a, b):
    return (a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0])


def fixture(grid, mode, direction):
    lx, ly, lz = DIMENSIONS
    nx, ny, nz = grid
    source, outward = direction*160., direction*14.
    material = "isotropic 2.5" if mode == "isotropic" else "anisotropic 3.5 2.7 1.6 -0.47 0.31 -0.19"
    return f"""TOXAL_PROJECT {1 if mode == 'isotropic' else 2}
project thermal-potential
geometry box box {lx} {ly} {lz}
mesh grid box structured_tet {nx} {ny} {nz}
material solid {material}
study steady steady_heat grid solid
source steady {source}
solver steady cg ic0 3000 1e-13 1e-14
boundary steady box xmin temperature {REFERENCE}
boundary steady box ymin outward_flux {outward}
boundary steady box xmax convection 13 {REFERENCE + direction*12}
boundary steady box zmax convection 7 {REFERENCE - direction*6}
end
"""


class Potential:
    def __init__(self, points, cells, tensor, direction):
        self.tensor = tensor
        self.source = direction*160.
        self.outward = direction*14.
        self.cells, self.films, self.flux_faces = [], [], []
        incidence = Counter(tuple(sorted(face)) for tet in cells for face in combinations(tet, 3))
        for i, j, k, m in cells:
            a, b, c = (subtract(points[n], points[i]) for n in (j, k, m))
            dual = (cross(b, c), cross(c, a), cross(a, b))
            jac = dot(a, dual[0])
            require(abs(jac) > 0., "Degenerate tetrahedron")
            self.cells.append(((i, j, k, m), abs(jac)/6, dual, jac))
        near(math.fsum(cell[1] for cell in self.cells), math.prod(DIMENSIONS), 1e-12, "Box volume")
        for face, count in incidence.items():
            require(count in (1, 2), "Invalid face incidence")
            if count != 1:
                continue
            a, b, c = (points[i] for i in face)
            area = math.hypot(*cross(subtract(b, a), subtract(c, a)))/2
            if a[1] == b[1] == c[1] == 0.:
                self.flux_faces.append((face, area))
            for normal, value, h, ambient_rise in FILMS:
                if a[normal] == b[normal] == c[normal] == value:
                    self.films.append((face, area*h, direction*ambient_rise))
        lx, ly, lz = DIMENSIONS
        near(math.fsum(area for _, area in self.flux_faces), lx*lz, 1e-12, "Loaded face area")
        near(math.fsum(h_area for _, h_area, _ in self.films), 13*ly*lz+7*lx*ly, 1e-12, "Film area weights")

    def conduction(self, field):
        for (i, j, k, m), volume, dual, jac in self.cells:
            delta = tuple(field[n]-field[i] for n in (j, k, m))
            gradient = tuple(dot(delta, axis)/jac for axis in zip(*dual))
            kg = tuple(dot(gradient, row) for row in self.tensor)
            yield volume * dot(gradient, kg)

    def work(self, field):
        volume = math.fsum(dv * math.fsum(field[i] for i in cell)/4
                          for cell, dv, _, _ in self.cells)
        flux = math.fsum(da * math.fsum(field[i] for i in face)/3 for face, da in self.flux_faces)
        film = math.fsum(h_area * rise * math.fsum(field[i] for i in face)/3
                         for face, h_area, rise in self.films)
        return self.source*volume - self.outward*flux + film

    def film_power(self, field):
        return math.fsum(h_area * (math.fsum(field[i] for i in face)/3 - rise)
                         for face, h_area, rise in self.films)

    def stiffness(self, field, *, lumped=False):
        def mean_square(face):
            vals = tuple(field[i] for i in face)
            square_sum = dot(vals, vals)
            # Exact integral of the square of linear barycentric interpolation.
            return square_sum/3 if lumped else (math.fsum(vals)**2 + square_sum)/12

        return math.fsum(self.conduction(field)) + math.fsum(
            h_area * mean_square(face) for face, h_area, _ in self.films)

    def energy(self, field, *, lumped=False):
        return 0.5*self.stiffness(field, lumped=lumped) - self.work(field)

    def directional(self, field, delta, *, lumped=False):
        plus = tuple(u + d for u, d in zip(field, delta, strict=True))
        minus = tuple(u - d for u, d in zip(field, delta, strict=True))
        base = self.energy(field, lumped=lumped)
        before, after = self.energy(minus, lumped=lumped), self.energy(plus, lumped=lumped)
        return (after-before)/2, before-base, after-base


def run(runner, work):
    rows = []
    for grid in ((4, 4, 4), (8, 6, 4)):
        for mode, tensor in TENSORS.items():
            for direction in (-1, 1):
                project, vtk = work/"box.toxal", work/"box.vtk"
                project.write_text(fixture(grid, mode, direction), encoding="ascii")
                metrics, (points, cells, kelvin, _flux) = solve(runner, project, vtk)
                thermal = Potential(points, cells, tensor, direction)
                field = tuple(t - REFERENCE for t in kelvin)
                x, y, z = DIMENSIONS
                center = points.index(tuple(a/2 for a in DIMENSIONS))
                bump = tuple(float(i == center) for i in range(len(points)))
                require(all(0 < coord < limit
                            for cell in cells if center in cell for i in cell
                            for coord, limit in zip(points[i], DIMENSIONS, strict=True)),
                        "Interior control must not change even boundary-adjacent gradients")
                broad = tuple(0.5*(u/x)*(0.7+0.2*v/y-0.1*w/z) for u, v, w in points)
                near(metrics["balance_defect_W"], 0., 2e-8, "Native global heat balance")
                film_power = thermal.film_power(field)
                near(film_power, metrics["convection_out_W"], 2e-8, "Independently integrated film power")
                near(thermal.stiffness(field) - thermal.work(field), 0., TOLERANCE,
                     "P1 physical stiffness equals source and boundary work")
                trials = {}
                for label, delta in (("interior", bump), ("boundary", broad)):
                    slope, left, right = thermal.directional(field, delta)
                    curvature = thermal.stiffness(delta)
                    near(slope, 0., TOLERANCE, "Stationary exact-quadrature thermal potential")
                    near(left, curvature/2, TOLERANCE, "Negative trial potential increase")
                    near(right, curvature/2, TOLERANCE, "Positive trial potential increase")
                    require(curvature > 0., "Expected positive response to nonzero admissible perturbation")
                    trials[label] = {"slope_W_K": slope, "positive_increment_W_K": right,
                                     "negative_increment_W_K": left, "curvature_W_K": curvature}
                # An interior error leaves exterior fluxes, face values and the
                # imposed source unchanged, so global heat balance cannot see it.
                changed = tuple(t+d for t, d in zip(field, bump, strict=True))
                near(thermal.film_power(changed), film_power, 0., "Interior mutant keeps film power")
                slope, _, _ = thermal.directional(changed, bump)
                near(slope, trials["interior"]["curvature_W_K"], TOLERANCE, "Interior negative control")
                require(abs(slope) > 0.05, "Interior mutant unexpectedly stationary")
                lumped_slope, _, _ = thermal.directional(field, broad, lumped=True)
                require(abs(lumped_slope) > 1e-6, "Lumped Robin mutant unexpectedly stationary")
                rows.append({"grid": grid, "material": mode, "direction": direction,
                             "native_balance_W": metrics["balance_defect_W"],
                             "verified_film_power_W": film_power, "trials": trials,
                             "interior_K_error_slope_W_K": slope, "lumped_film_slope_W_K": lumped_slope})
    return {"native_solves": len(rows), "directional_tolerance_W_K": TOLERANCE, "cases": rows}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("runner", type=Path)
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as directory:
        print(json.dumps(run(args.runner.resolve(), Path(directory)), indent=2, allow_nan=False))
