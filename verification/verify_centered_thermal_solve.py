"""Measure temperature and heat flux against a one-dimensional slab oracle."""
import argparse
import json
import math
from pathlib import Path
import tempfile

from verify_thermal_project import solve


def run(runner, work):
    report = []
    for label, hot, ambient, h, n, pc, robin_only in (
        ("equilibrium", 300., 300., 1.e5, 8, "jacobi", False),
        ("equilibrium-robin-only", 300., 300., 1.e5, 8, "jacobi", True),
        ("small-positive-gradient", 300.0001, 300., 1.e5, 8, "jacobi", False),
        ("small-negative-gradient", 300., 300.0001, 1.e5, 8, "jacobi", False),
        ("ordinary-wall", 400., 300., 12., 8, "ic0", False),
        ("wide-range-wall", 400., 0.001, 12., 8, "ic0", False),
    ):
        p = work / f"{label}.toxal"
        anchor = (f"boundary steady wall xmin convection {h:.17g} {hot:.17g}"
                  if robin_only else f"boundary steady wall xmin temperature {hot:.17g}")
        p.write_text(f"""TOXAL_PROJECT 1
project passive-box
geometry wall box 0.5 0.5 0.5
mesh tets wall structured_tet {n} {n} {n}
material homogeneous isotropic 2
study steady steady_heat tets homogeneous
source steady 0
solver steady cg {pc} 2000 1e-10 0
{anchor}
boundary steady wall xmax convection {h:.17g} {ambient:.17g}
end
""", encoding="ascii")
        metrics, (xyz, tetrahedra, t, q) = solve(runner, p, work / f"{label}.vtk")
        expected = (hot - ambient) / (0.5 / 2 + 1 / h)
        error_t = max(abs(observed - (hot - expected * row[0] / 2)) for row, observed in zip(xyz, t, strict=True))
        error_q = max(math.dist(row, (expected, 0., 0.)) for row in q)
        anchored_exactly = robin_only or all(x != 0 or value == hot for (x, _, _), value in zip(xyz, t, strict=True))
        tol_t = 1e-9 if h > 1e4 else 2e-7
        tol_q = 4e-8 if h > 1e4 else 5e-6
        # A zero-drive, zero-source system has exact constant equilibrium.
        if expected == 0:
            tol_t = tol_q = 0.
        expected_convection = expected * 0.25
        power_error = abs(metrics["convection_out_W"] - expected_convection)
        tol_power = 0. if expected == 0 else (3e-9 if h > 1e4 else 1e-6)
        report.append(dict(case=label, nodes=len(xyz), tetrahedra=len(tetrahedra),
                           expected_flux_W_m2=expected, max_temperature_error_K=error_t,
                           max_flux_error_W_m2=error_q, reported_convection_W=metrics["convection_out_W"],
                           convection_error_W=power_error, reported_residual_W=metrics["residual"], iterations=int(metrics["iterations"]),
                           exact_dirichlet=anchored_exactly, passed=anchored_exactly and error_t <= tol_t and error_q <= tol_q and power_error <= tol_power))
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("runner", type=Path)
    parser.add_argument("--json", type=Path)
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as tmp:
        results = run(args.runner.resolve(), Path(tmp))
    report = json.dumps(results, indent=2, allow_nan=False) + "\n"
    if args.json:
        args.json.write_text(report, encoding="utf-8")
    print(report, end="")
    return 0 if all(row["passed"] for row in results) else 1


if __name__ == "__main__":
    raise SystemExit(main())
