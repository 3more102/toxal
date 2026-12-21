"""Verify affine load superposition on exported stationary box fields."""
import argparse
import json
import math
from pathlib import Path
import tempfile

from verify_thermal_project import near, require, solve


CHANNELS = ("source_W_m3", "outward_flux_W_m2", "ambient_K", "fixed_K")
POWER = ("generated_W", "neumann_out_W", "convection_out_W", "fixed_out_W")
BASE = (0., 0., 310., 330.)
STEPS = (120., 25., 10., 12.)
WEIGHTS = ((-2.25, 1.5, .5, -1.25), (1.1, -.5, -.8, 1.2))
LENGTHS = (.5, .375, .25)
T_LIMIT, Q_LIMIT, P_LIMIT = 2e-8, 2e-6, 2e-8


def fixture(grid, tensor, values):
    source, outward, ambient, fixed = values
    material = "anisotropic 3.4 2.5 1.6 -0.47 0.31 -0.19" if tensor else "isotropic 2.5"
    return f"""TOXAL_PROJECT {2 if tensor else 1}
project box-superposition
geometry box box {' '.join(map(str, LENGTHS))}
mesh grid box structured_tet {' '.join(map(str, grid))}
material solid {material}
study thermal steady_heat grid solid
source thermal {source:.17g}
solver thermal cg ic0 3000 1e-13 1e-14
boundary thermal box xmin temperature {fixed:.17g}
boundary thermal box xmax convection 13 {ambient:.17g}
boundary thermal box ymin outward_flux {outward:.17g}
boundary thermal box zmax convection 7 300
end
"""


def predicted(base, stages, weights):
    # Superpose perturbations around a nonuniform reference, not absolute K.
    return math.fsum((base, *(a * (value - base) for a, value in zip(weights, stages, strict=True))))


def errors(reference, bases, mixed, weights):
    common, power, nodes, flux = reference
    require(all(row[0] == common for row in (*bases, mixed)), "Compared exports used different meshes")
    _, mp, mt, mq = mixed
    dt = max(abs(t - predicted(base, stages, weights))
             for t, base, *stages in zip(mt, nodes, *(r[2] for r in bases), strict=True))
    dq = max(math.dist(q, tuple(predicted(base, stages, weights)
                               for base, *stages in zip(q0, *qb, strict=True)))
             for q, q0, *qb in zip(mq, flux, *(r[3] for r in bases), strict=True))
    dp = dict(zip(POWER, (abs(actual - predicted(base, stages, weights))
                        for actual, base, *stages in zip(mp, power, *(r[1] for r in bases),
                                                         strict=True)), strict=True))
    return {"max_node_error_K": dt, "max_cell_flux_error_W_m2": dq, "power_errors_W": dp}


def accept(row):
    near(row["max_node_error_K"], 0., T_LIMIT, "Nodal thermal superposition")
    near(row["max_cell_flux_error_W_m2"], 0., Q_LIMIT, "Cellwise vector heat-flux superposition")
    for name, error in row["power_errors_W"].items():
        near(error, 0., P_LIMIT, name + " superposition")


def native(runner, work, grid, tensor, values):
    project, vtk = work / "study.toxal", work / "field.vtk"
    project.write_text(fixture(grid, tensor, values), encoding="ascii")
    report, (points, cells, nodes, flux) = solve(runner, project, vtk)
    require(all(map(math.isfinite, nodes)) and all(math.isfinite(x) for f in flux for x in f),
            "Nonfinite exported field")
    require(report["residual"] <= max(1e-14, 1e-13 * report["initial_residual"]),
            "Expected converged linear solve")
    near(report["balance_defect_W"], 0., P_LIMIT, "Global energy ledger")
    x, y, z = LENGTHS
    near(report["generated_W"], values[0] * x * y * z, P_LIMIT, "Volume source integral")
    near(report["neumann_out_W"], values[1] * x * z, P_LIMIT, "Signed prescribed face load")
    fixed_error = max(abs(t - values[3]) for p, t in zip(points, nodes, strict=True) if p[0] == 0.)
    near(fixed_error, 0., T_LIMIT, "Prescribed nodal temperature")
    return ((points, cells), [report[name] for name in POWER], nodes, flux), report["balance_defect_W"]


def run(runner, work):
    rows, control = [], None
    native_solves = 0

    def collect(grid, tensor, values):
        nonlocal native_solves
        native_solves += 1
        return native(runner, work, grid, tensor, values)

    for grid in ((3, 3, 2), (10, 8, 6)):
        for tensor in (False, True):
            ref, _ = collect(grid, tensor, BASE)
            require(max(ref[2]) - min(ref[2]) > 10, "Reference is not a nonuniform wall")
            stages = [collect(grid, tensor, tuple(b + (d if i == j else 0.)
                                                 for i, (b, d) in enumerate(zip(BASE, STEPS))))[0]
                      for j in range(len(CHANNELS))]
            for weights in WEIGHTS:
                values = tuple(b + a*d for b, a, d in zip(BASE, weights, STEPS, strict=True))
                mixed, balance = collect(grid, tensor, values)
                result = errors(ref, stages, mixed, weights)
                accept(result)
                rows.append({"grid": grid, "tensor": tensor, "weights": weights,
                             "nodes": len(mixed[2]), "cells": len(mixed[3]),
                             "global_balance_defect_W": balance, **result})

                if tensor and grid == (10, 8, 6) and weights == WEIGHTS[0]:
                    # A physically consistent solve of the wrong problem still
                    # has a nearly exact global heat balance.
                    source, outward, ambient, fixed = values
                    wrong, wrong_balance = collect(grid, tensor, (source, -outward, ambient, fixed))
                    control = {"global_balance_defect_W": wrong_balance, **errors(ref, stages, wrong, weights)}
                    require(control["max_node_error_K"] > .5 and control["max_cell_flux_error_W_m2"] > 10,
                            "Wrong prescribed-flux sign is not a strong field control")
                    try:
                        accept(control)
                    except AssertionError:
                        control["rejected"] = True
                    else:
                        raise AssertionError("Wrong imposed flux escaped the superposition check")
    require(control is not None, "Missing wrong-flux control")
    return {"channels": CHANNELS, "reference": BASE, "basis_steps": STEPS,
            "native_solves": native_solves, "cases": rows, "wrong_flux_control": control,
            "thresholds": {"node_K": T_LIMIT, "flux_W_m2": Q_LIMIT, "power_W": P_LIMIT}}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("runner", type=Path)
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as directory:
        print(json.dumps(run(args.runner.resolve(), Path(directory)), indent=2, allow_nan=False))
