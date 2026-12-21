"""Compare stationary box CG preconditioners against an exact oblique-flux wall."""
import argparse
import json
import math
from pathlib import Path
import tempfile

from verify_thermal_project import near, require, solve


WARM, COOL = 370., 310.
PRECONDITIONERS = ("none", "jacobi", "ic0")
# Off-diagonals produce transverse currents despite a purely x-directed
# temperature gradient. Opposed face loads must cancel as signed powers.
CASE_TENSORS = ((3., 2.5, 2., .6, -.25, .1),
                (3., 3., 4., 2.9, -.2, .1))
CASES = (("regular", (8, 5, 4), (.5, .375, .25), CASE_TENSORS[0]),
         ("thin-high-coupling", (24, 8, 6), (.5, .25, .03125), CASE_TENSORS[1]))
T_LIMIT, Q_LIMIT, P_LIMIT = 2e-8, 2e-6, 2e-8


def fixture(grid, lengths, tensor, pc, *, absolute=1e-13):
    qx, qy, qz = (tensor[i] * (WARM-COOL) / lengths[0] for i in (0, 3, 4))
    return f"""TOXAL_PROJECT 2
project cg-agreement
geometry wall box {' '.join(map(str, lengths))}
mesh grid wall structured_tet {' '.join(map(str, grid))}
material solid anisotropic {' '.join(map(str, tensor))}
study thermal steady_heat grid solid
source thermal 0
solver thermal cg {pc} 10000 1e-13 {absolute:.17g}
boundary thermal wall xmin temperature {WARM}
boundary thermal wall xmax temperature {COOL}
boundary thermal wall ymin outward_flux {-qy}
boundary thermal wall ymax outward_flux {qy}
boundary thermal wall zmin outward_flux {-qz}
boundary thermal wall zmax outward_flux {qz}
end
""", (qx, qy, qz)


def assess(runner, work, grid, lengths, tensor, pc, *, loose=False):
    absolute = 1e5 if loose else 1e-13
    project, vtk = work/"case.toxal", work/"field.vtk"
    staged, q = fixture(grid, lengths, tensor, pc, absolute=absolute)
    project.write_text(staged, encoding="ascii")
    s, (points, cells, values, flux) = solve(runner, project, vtk)
    require(s["iterations"] <= 10000 and s["residual"] <= max(absolute, 1e-13*s["initial_residual"]),
            "Runner did not satisfy the requested CG tolerance")
    require(all(map(math.isfinite, values)) and all(math.isfinite(x) for f in flux for x in f),
            "Nonfinite exported temperature or flux")
    for key in ("generated_W", "neumann_out_W", "convection_out_W"):
        near(s[key], 0., P_LIMIT, key)
    if not loose:
        # Both x-cap currents and both pairs of transverse fluxes cancel.
        for key in ("balance_defect_W", "fixed_out_W"):
            near(s[key], 0., P_LIMIT, key)
    dt = max(abs(t - (WARM + (COOL-WARM)*p[0]/lengths[0]))
             for p, t in zip(points, values, strict=True))
    dq = max(math.dist(f, q) for f in flux)
    return ({"iterations": int(s["iterations"]), "initial_residual_W": s["initial_residual"],
             "residual_W": s["residual"], "balance_W": s["balance_defect_W"],
             "nodes": len(points), "tetrahedra": len(cells), "analytical_flux_W_m2": q,
             "max_exact_temperature_error_K": dt, "max_exact_flux_error_W_m2": dq},
            (points, cells, values, flux))


def run(runner, work):
    rows = []
    for name, grid, lengths, tensor in CASES:
        base = None
        for pc in PRECONDITIONERS:
            row, field = assess(runner, work, grid, lengths, tensor, pc)
            near(row["max_exact_temperature_error_K"], 0., T_LIMIT, "Exact nodal temperature")
            near(row["max_exact_flux_error_W_m2"], 0., Q_LIMIT, "Exact cell flux vector")
            if base is None:
                base = field
            require(base[:2] == field[:2], "Preconditioner changed the mesh")
            dt = max(abs(a-b) for a, b in zip(base[2], field[2], strict=True))
            dq = max(math.dist(a, b) for a, b in zip(base[3], field[3], strict=True))
            near(dt, 0., T_LIMIT, "Temperature change from unpreconditioned CG")
            near(dq, 0., Q_LIMIT, "Flux change from unpreconditioned CG")
            rows.append({"case": name, "grid": grid, "lengths_m": lengths, "preconditioner": pc,
                         "max_temperature_change_from_none_K": dt,
                         "max_flux_change_from_none_W_m2": dq, **row})
    # A physically meaningful comparison must detect a result that meets its
    # loose tolerance without resolving its temperature field.
    _, grid, lengths, tensor = CASES[1]
    loose, _ = assess(runner, work, grid, lengths, tensor, "ic0", loose=True)
    require(loose["iterations"] == 0 and loose["max_exact_temperature_error_K"] > 5.,
            "Loose reference is not an independent observable failure")
    return {"native_solves": len(rows)+1, "cases": rows, "loose_tolerance_control": loose,
            "thresholds": {"temperature_K": T_LIMIT, "flux_W_m2": Q_LIMIT}}


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("runner", type=Path)
    args = p.parse_args()
    with tempfile.TemporaryDirectory() as temp:
        print(json.dumps(run(args.runner.resolve(), Path(temp)), indent=2, allow_nan=False))
