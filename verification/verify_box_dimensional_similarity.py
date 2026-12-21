"""Check similarity laws using native solves of geometrically scaled stationary boxes."""
import argparse
import json
import math
from pathlib import Path
import tempfile

from verify_thermal_project import near, require, solve

LENGTHS = (0.41, 0.27, 0.16)
TENSOR = (3.5, 2.7, 1.6, -0.47, 0.31, -0.19)
SOURCE = -125.0
HEAT_FLUX = (-24.0, 8.0)
POWER_KEYS = ("generated_W", "fixed_out_W", "convection_out_W", "neumann_out_W")
LIMITS = {
    "coordinate_error_m_at_reference_scale": 1e-12,
    "temperature_error_K": 3e-8,
    "flux_error_W_m2_at_reference_scale": 3e-7,
    "budget_error_W_at_reference_scale": 3e-8,
    "balance_error_W_at_reference_scale": 3e-8,
}


def model_text(length_factor, conductivity_factor, *, omit_film_scaling=False):
    lengths = " ".join(repr(v * length_factor) for v in LENGTHS)
    tensor = " ".join(repr(v * conductivity_factor) for v in TENSOR)
    flux_factor = conductivity_factor / length_factor
    film_factor = 1.0 if omit_film_scaling else flux_factor
    source = SOURCE * flux_factor / length_factor
    # The discrete weak forms (including RHS and absolute residual) scale by a*s.
    absolute_tolerance = 1e-14 * conductivity_factor * length_factor
    return f"""TOXAL_PROJECT 2
project dimensional_similarity
geometry box box {lengths}
mesh tets box structured_tet 7 5 4
material material anisotropic {tensor}
study steady steady_heat tets material
source steady {source}
solver steady cg ic0 3000 1e-13 {absolute_tolerance}
boundary steady box xmin temperature 318
boundary steady box xmax convection {14.0 * film_factor} 300
boundary steady box ymin outward_flux {HEAT_FLUX[0] * flux_factor}
boundary steady box ymax convection {6.5 * film_factor} 309
boundary steady box zmax outward_flux {HEAT_FLUX[1] * flux_factor}
end
"""


def compare(reference, candidate, length_factor, conductivity_factor):
    ref_metrics, (ref_points, ref_cells, ref_temps, ref_flux) = reference
    metrics, (points, cells, temps, flux) = candidate
    require(len(ref_points) == len(points) and ref_cells == cells,
            "Similarity requires the same ordered structured mesh")
    for summary, coordinates, temperatures, fluxes in (
        (ref_metrics, ref_points, ref_temps, ref_flux), (metrics, points, temps, flux)
    ):
        require(all(math.isfinite(x) for x in (*summary.values(), *temperatures))
                and all(math.isfinite(v) for group in (coordinates, fluxes) for row in group for v in row),
                "Nonfinite data in native result")
    power_factor = conductivity_factor * length_factor
    flux_factor = conductivity_factor / length_factor
    result = {
        "length_factor": length_factor,
        "conductivity_factor": conductivity_factor,
        "coordinate_error_m_at_reference_scale": max(
            math.dist(p, [v / length_factor for v in p_scaled])
            for p, p_scaled in zip(ref_points, points)),
        "temperature_error_K": max(abs(a - b) for a, b in zip(ref_temps, temps)),
        "flux_error_W_m2_at_reference_scale": max(
            math.dist(q, [v / flux_factor for v in q_scaled])
            for q, q_scaled in zip(ref_flux, flux)),
        "budget_error_W_at_reference_scale": max(
            abs(metrics[key] / power_factor - ref_metrics[key]) for key in POWER_KEYS),
        "balance_error_W_at_reference_scale": abs(metrics["balance_defect_W"] / power_factor),
    }
    return result


def check(row):
    for metric, limit in LIMITS.items():
        near(row[metric], 0.0, limit, metric)


def run(runner, work):
    def fixture(s, a, *, omit_film_scaling=False):
        project, vtk = work / "box.toxal", work / "box.vtk"
        project.write_text(model_text(s, a, omit_film_scaling=omit_film_scaling), encoding="ascii")
        metrics, data = solve(runner, project, vtk)
        near(metrics["generated_W"] / (s * a), SOURCE * math.prod(LENGTHS), 3e-10,
             "Analytic generation")
        x, y, z = LENGTHS
        near(metrics["neumann_out_W"] / (s * a), HEAT_FLUX[0] * x * z + HEAT_FLUX[1] * x * y,
             3e-10, "Analytic prescribed outward power")
        return metrics, data

    reference = fixture(1.0, 1.0)
    length_factors = (0.001, 0.03125, 8.0, 1000.0)
    conductivity_factors = (0.125, 1.0, 16.0)
    rows = []
    for s in length_factors:
        for a in conductivity_factors:
            row = compare(reference, fixture(s, a), s, a)
            check(row)
            rows.append(row)

    # Keep the same nominal geometry/source/flux scaling but forget to scale h.
    s, a = 8.0, 1.0
    control = compare(reference, fixture(s, a, omit_film_scaling=True), s, a)
    near(control["balance_error_W_at_reference_scale"], 0.0, LIMITS["balance_error_W_at_reference_scale"],
         "Wrong h still gives a globally balanced calculation")
    try:
        check(control)
    except AssertionError:
        pass
    else:
        raise AssertionError("Wrong h escaped the dimensional similarity acceptance criteria")
    require(control["temperature_error_K"] > 1.0 and control["flux_error_W_m2_at_reference_scale"] > 1.0,
            "Wrong h must fail the field checks, not just the global budget")
    return {
        "nodes": len(reference[1][0]),
        "tets": len(reference[1][1]),
        "reference_powers_W": {k: reference[0][k] for k in POWER_KEYS},
        "tolerances": LIMITS,
        "rows": rows,
        "unchanged_film_coefficient_control": control,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("runner", type=Path)
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as directory:
        print(json.dumps(run(args.runner.resolve(), Path(directory)), indent=2, sort_keys=True,
                         allow_nan=False))
