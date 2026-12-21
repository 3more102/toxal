"""Characterize mesh-dependent envelope excursions for ordinary thermal boxes."""
import argparse
import json
import math
from pathlib import Path
import tempfile

from verify_thermal_project import near, require, solve


GRIDS = ((4, 4, 2), (8, 8, 4), (16, 16, 8), (24, 24, 12))
LENGTH, WIDTH, HEIGHT = 0.5, 0.5, 0.125
HOT, AMBIENT = 400., 300.
FILM, K = 5., 2.
ROUND_OFF_K = 2e-8  # screening threshold for individual reported node counts
REFINED_SCREEN_K = 0.025  # fixture-specific, not a claim of general monotonicity


def fixture(grid, cross):
    nx, ny, nz = grid
    material = f"anisotropic {K} {K} 1.5 {K * cross:.17g} 0 0" if cross else f"isotropic {K}"
    return f"""TOXAL_PROJECT {2 if cross else 1}
project temperature-envelope
geometry box box {LENGTH} {WIDTH} {HEIGHT}
mesh grid box structured_tet {nx} {ny} {nz}
material solid {material}
study thermal steady_heat grid solid
source thermal 0
solver thermal cg ic0 3000 1e-13 1e-14
boundary thermal box xmin temperature {HOT}
boundary thermal box xmax convection {FILM} {AMBIENT}
end
"""


def diagnostic(points, temperatures):
    # These bounds apply only to this source-free fixture with no external
    # imposed flux; they are not universal temperature limits.
    ilo = min(range(len(temperatures)), key=temperatures.__getitem__)
    ihi = max(range(len(temperatures)), key=temperatures.__getitem__)
    cold, hot = temperatures[ilo], temperatures[ihi]
    return {
        "min_K": cold, "min_location_m": points[ilo],
        "max_K": hot, "max_location_m": points[ihi],
        "max_excursion_K": max(0., AMBIENT - cold, hot - HOT),
        "nodes_below_envelope": sum(value < AMBIENT-ROUND_OFF_K for value in temperatures),
        "nodes_above_envelope": sum(value > HOT+ROUND_OFF_K for value in temperatures),
    }


def run(runner, folder):
    path, vtk = folder / "box.toxal", folder / "box.vtk"
    rows = []
    analytical_flux = (HOT - AMBIENT) / (LENGTH/K + 1/FILM)
    for cross in (0., 0.98, 0.999):
        series = []
        for grid in GRIDS:
            path.write_text(fixture(grid, cross), encoding="ascii")
            metrics, (points, cells, temps, _flux) = solve(runner, path, vtk)
            require(all(map(math.isfinite, temps)), "Expected finite nodal temperatures")
            result = diagnostic(points, temps)
            near(result["min_K"], metrics["min_K"], 0., "Nodal minimum equals reported minimum")
            near(result["max_K"], metrics["max_K"], 0., "Nodal maximum equals reported maximum")
            near(metrics["balance_defect_W"], 0., 2e-8, "Global heat balance")
            near(metrics["generated_W"], 0., 0., "No internal generation")
            near(metrics["neumann_out_W"], 0., 0., "No imposed flux")
            require(metrics["convection_out_W"] > 0. > metrics["fixed_out_W"],
                    "Expected net outward film and inward hot-face power")
            require(metrics["residual"] <= max(1e-14, 1e-13*metrics["initial_residual"]),
                    "Expected tight linear solver termination")
            error = None
            if not cross:
                error = max(abs(t - (HOT - analytical_flux * x/K)) for (x, _, _), t in zip(points, temps))
                near(error, 0., 2e-8, "Independent isotropic wall solution")
                near(metrics["convection_out_W"], analytical_flux*WIDTH*HEIGHT, 2e-8,
                     "Independent isotropic film power")
                require(not result["nodes_below_envelope"] and not result["nodes_above_envelope"],
                        "Isotropic reference exceeds prescribed envelope")
            series.append(result["max_excursion_K"])
            rows.append({"grid": grid, "cross_coefficient_ratio": cross,
                         "nodes": len(points), "tetrahedra": len(cells),
                         **result, "max_isotropic_error_K": error,
                         "cg_residual_W": metrics["residual"],
                         "global_heat_defect_W": metrics["balance_defect_W"]})
        # A future method with a smaller coarse excursion is welcome.
        # Only constrain this particular fixture's refined residual excursion.
        require(series[-1] <= REFINED_SCREEN_K, "Refined box envelope worsened")
        if series[0] > 0.1:
            require(series[-1] < series[0]/10, "Refinement did not reduce coarse excursion by 10×")
    return {"native_solves": len(rows), "envelope_K": [AMBIENT, HOT],
            "node_count_screen_K": ROUND_OFF_K,
            "finest_fixture_screen_K": REFINED_SCREEN_K, "cases": rows}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("runner", type=Path)
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as directory:
        print(json.dumps(run(args.runner.resolve(), Path(directory)), indent=2, allow_nan=False))
