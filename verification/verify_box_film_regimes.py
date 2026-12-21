"""Independent resistance-network benchmark for film- and conduction-limited boxes."""
import argparse
import json
import math
from pathlib import Path
import tempfile

from verify_thermal_project import near, require, solve

L, W, H = 0.5, 0.25, 0.125
AREA = W * H
K = 2.0
HOT, COLD = 360., 300.
BIOT_NUMBERS = (1e-4, 1e-2, 1., 1e2, 1e4)
GRIDS = ((4, 2, 2), (20, 3, 3))


def independent_reference(biot):
    """Exact source-free slab: q=(T_l-T_r)/(1/h_l+L/k+1/h_r)."""
    hl = biot * K / L
    hr = 3. * hl
    q = (HOT - COLD) / math.fsum((1 / hl, L / K, 1 / hr))
    return hl, hr, q, HOT - q / hl


def input_text(biot, grid, pc, *, loose=False):
    hl, hr, _, _ = independent_reference(biot)
    nx, ny, nz = grid
    absolute = 1 if loose else 1e-12
    return f"""TOXAL_PROJECT 1
project film_regime
geometry slab box {L} {W} {H}
mesh grid slab structured_tet {nx} {ny} {nz}
material solid isotropic {K}
study steady steady_heat grid solid
source steady 0
solver steady cg {pc} 6000 1e-13 {absolute}
boundary steady slab xmin convection {hl:.17g} {HOT}
boundary steady slab xmax convection {hr:.17g} {COLD}
end
"""


def face_powers(points, cells, temperatures, grid, films):
    # Integrate h*(T - T_ambient) on each face independently. Subtract
    # ambient from the nodes before integration to avoid an unnecessary
    # cancellation between absolute-temperature integrals.
    powers = []
    for x, (film, ambient) in zip((0., L), films):
        terms, areas = [], {}
        for cell in cells:
            nodes = tuple(i for i in cell if points[i][0] == x)
            if len(nodes) != 3:
                continue
            a, b, c = (points[i] for i in nodes)
            area = abs((b[1] - a[1]) * (c[2] - a[2])
                       - (b[2] - a[2]) * (c[1] - a[1])) / 2
            key = tuple(sorted(nodes))
            require(area > 0 and key not in areas, "Degenerate or repeated cap triangle")
            areas[key] = area
            terms.append(area * math.fsum(temperatures[i] - ambient for i in nodes) / 3)
        require(len(areas) == 2 * grid[1] * grid[2], "Missing cap triangles")
        near(math.fsum(areas.values()), AREA, 1e-14, "Cap area [m^2]")
        powers.append(film * math.fsum(terms))
    return powers


def assess(runner, work, biot, grid, pc, *, loose=False):
    case, vtk = work / "case.toxal", work / "field.vtk"
    case.write_text(input_text(biot, grid, pc, loose=loose), encoding="ascii")
    hl, hr, q, t0 = independent_reference(biot)
    summary, (points, cells, t, flux) = solve(runner, case, vtk)
    cap = face_powers(points, cells, t, grid, ((hl, HOT), (hr, COLD)))
    power = q * AREA
    return dict(biot_hot=biot, biot_cold=3 * biot, grid=grid, preconditioner=pc,
                tetrahedra=len(cells), iterations=int(summary["iterations"]),
                predicted_through_power_W=power, integrated_film_power_W=cap,
                temperature_max_error_K=max(abs(v - (t0 - q * p[0] / K)) for p, v in zip(points, t)),
                flux_relative_max_error=max(math.dist(f, (q, 0., 0.)) / q for f in flux),
                film_relative_max_error=max(abs(a - b) / power for a, b in zip(cap, (-power, power))),
                reported_balance_defect_W=summary["balance_defect_W"],
                reported_generation_W=summary["generated_W"],
                reported_fixed_power_W=summary["fixed_out_W"])


def verify(row):
    # The exact solution is affine: expect accuracy, not convergence order.
    near(row["temperature_max_error_K"], 0., 2e-6, "Nodal temperature [K]")
    near(row["flux_relative_max_error"], 0., 3e-5, "Relative cell flux error")
    near(row["film_relative_max_error"], 0., 3e-5, "Relative signed cap power error")
    near(row["reported_balance_defect_W"], 0., 2e-5, "Reported energy balance [W]")
    near(row["reported_generation_W"], 0., 1e-14, "No heat generation [W]")
    near(row["reported_fixed_power_W"], 0., 1e-14, "No fixed-face power [W]")


def run(runner, work):
    rows = []
    for biot in BIOT_NUMBERS:
        for grid in GRIDS:
            for pc in ("jacobi", "ic0"):
                row = assess(runner, work, biot, grid, pc)
                verify(row)
                rows.append(row)
    loose = assess(runner, work, BIOT_NUMBERS[0], GRIDS[0], "ic0", loose=True)
    # A native solve can satisfy a deliberately loose algebraic tolerance
    # yet predict no heat flux. An absolute net-watt check alone accepts it.
    near(loose["reported_balance_defect_W"], 0., 1e-3, "Loose absolute balance screen [W]")
    require(loose["iterations"] == 0 and loose["flux_relative_max_error"] > .99
            and loose["film_relative_max_error"] > .99, "Weak negative control")
    try:
        verify(loose)
    except AssertionError:
        loose["rejected_by_analytical_acceptance"] = True
    else:
        raise AssertionError("Effectively zero-throughput control escaped analytical acceptance")
    return {"cases": rows, "loose_tolerance_control": loose}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("runner", type=Path)
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as work:
        result = run(args.runner.resolve(), Path(work))
    print(json.dumps(result, indent=2, allow_nan=False))
