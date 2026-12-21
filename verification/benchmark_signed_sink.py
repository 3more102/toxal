"""Verify and benchmark a volumetric thermal sink using an analytical slab field."""
import argparse
import csv
import json
import math
from pathlib import Path
import subprocess
import shutil
import sys
import tempfile
from time import perf_counter

from verify_thermal_project import integrate_two_film_caps, near, require, solve

LENGTH, WIDTH, HEIGHT, K, Q = 0.75, 0.25, 0.125, 3.0, -144.0
AREA = WIDTH * HEIGHT
FILMS = ((9.0, 297.0), (12.0, 307.5))
SCALES = (1e-6, 1.0, 1e6)
PRECONDITIONERS = ("none", "jacobi", "ic0")
TOL = 2e-7


def exact_temperature(x):
    return 294 - 9*x + 24*x*x


def exact_flux(x):
    return 27 - 144*x


def project_text(n, scale, preconditioner, source=Q):
    return f"""TOXAL_PROJECT 1
project sink-check
geometry sample box {LENGTH} {WIDTH} {HEIGHT}
mesh grid sample structured_tet {n} {n} {n}
material solid isotropic {K * scale:.17g}
study steady steady_heat grid solid
source steady {source * scale:.17g}
solver steady cg {preconditioner} 2000 1e-12 {1e-14 * scale:.17g}
boundary steady sample xmin convection {FILMS[0][0] * scale:.17g} {FILMS[0][1]}
boundary steady sample xmax convection {FILMS[1][0] * scale:.17g} {FILMS[1][1]}
end
"""


def check_energy(metrics, scale, source=Q):
    generated = source * LENGTH * AREA
    for field, expected in (
        ("generated_W", generated),
        ("convection_out_W", generated),
        ("fixed_out_W", 0.0),
        ("neumann_out_W", 0.0),
        ("balance_defect_W", 0.0),
    ):
        near(metrics[field] / scale, expected, TOL, field + " normalized by scale")


def field_errors(n, scale, data):
    points, cells, temperatures, fluxes = data
    require(len(points) == (n + 1)**3 and len(cells) == 6*n**3, "Unexpected structured grid")
    require(len(temperatures) == len(points) and len(fluxes) == len(cells), "Missing VTK fields")
    require(all(math.isfinite(t) for t in temperatures) and
            all(math.isfinite(q) for f in fluxes for q in f), "Nonfinite VTK field")
    low, high = integrate_two_film_caps(points, cells, temperatures, 0, LENGTH, n, AREA)
    film = [
        h * (integral - ambient * AREA)
        for (h, ambient), integral in zip(FILMS, (low, high))
    ]  # Divided by the common coefficient scale by using unscaled h.
    t_squared, q_squared = [], []
    for cell, flux in zip(cells, fluxes):
        x = math.fsum(points[i][0] for i in cell) / 4
        t_squared.append((math.fsum(temperatures[i] for i in cell) / 4
                          - exact_temperature(x))**2)
        q_squared.append(math.dist((q / scale for q in flux), (exact_flux(x), 0., 0.))**2)
    largest_node_error = max(abs(t - exact_temperature(p[0]))
                             for p, t in zip(points, temperatures))
    return (film, largest_node_error, math.sqrt(math.fsum(t_squared) / len(cells)),
            math.sqrt(math.fsum(q_squared) / len(cells)))


def benchmark_run(timer, runner, project):
    """Run a fresh solver process via GNU time to isolate Linux peak RSS."""
    with tempfile.TemporaryDirectory() as directory:
        stats = Path(directory) / "usage.txt"
        start = perf_counter()
        subprocess.run([timer, "-f", "%M %U %S", "-o", str(stats),
                        str(runner), "solve", str(project)], stdout=subprocess.DEVNULL,
                       timeout=90, check=True)
        wall_s = perf_counter() - start
        rss, user, system = stats.read_text(encoding="ascii").split()
        return {"wall_s": wall_s, "peak_rss_KiB": int(rss),
                "user_s": float(user), "system_s": float(system)}


def run(runner, work, sizes, repeats, timer):
    rows, measurements = [], []
    project, vtk = work / "sink.toxal", work / "sink.vtk"
    reference_film = (-exact_flux(0) * AREA, exact_flux(LENGTH) * AREA)
    for scale in SCALES:
        for preconditioner in PRECONDITIONERS:
            previous = None
            for n in sizes:
                project.write_text(project_text(n, scale, preconditioner), encoding="ascii")
                metrics, data = solve(runner, project, vtk)
                check_energy(metrics, scale)
                film, node_error, t_error, q_error = field_errors(n, scale, data)
                # A regression envelope for this case, not a certified a priori bound.
                near(node_error, 0, 1.1 / n**1.3, "Nodal polynomial field error [K]")
                for actual, expected in zip(film, reference_film):
                    near(actual, expected, TOL, "Individual inward film [normalized W]")
                if previous:
                    ratio = n / previous[0]
                    order_t = math.log(previous[1] / t_error, ratio)
                    order_q = math.log(previous[2] / q_error, ratio)
                    require(1.9 < order_t < 2.1 and .9 < order_q < 1.1,
                            f"Unexpected centroid convergence orders: {order_t:g}, {order_q:g}")
                else:
                    order_t, order_q = None, None
                previous = n, t_error, q_error
                row = dict(scale=scale, preconditioner=preconditioner, n=n,
                           nodes=int(metrics["nodes"]), tets=int(metrics["tetrahedra"]),
                           iterations=int(metrics["iterations"]),
                           residual_over_scale=metrics["residual"] / scale,
                           balance_over_scale_W=metrics["balance_defect_W"] / scale,
                           min_cap_out_over_scale_W=film[0], max_cap_out_over_scale_W=film[1],
                           max_node_error_K=node_error, centroid_T_rms_K=t_error,
                           centroid_flux_rms_over_scale_W_m2=q_error,
                           order_temperature=order_t, order_flux=order_q)
                rows.append(row)
                for repeat in range(1, repeats + 1):
                    measurements.append(dict(scale=scale, preconditioner=preconditioner,
                                             n=n, repeat=repeat, **benchmark_run(timer, runner, project)))

    # Run an opposite-sign physical model as an independent negative control.
    # Conservation alone accepts it; the intended signed field/power oracle cannot.
    n = sizes[-1]
    project.write_text(project_text(n, 1., "ic0", -Q), encoding="ascii")
    metrics, data = solve(runner, project, vtk)
    check_energy(metrics, 1., -Q)
    film, node_error, _, _ = field_errors(n, 1., data)
    require(node_error > 10 and any(abs(a-b) > 1 for a, b in zip(film, reference_film)),
            "Wrong-sign forcing did not fail the analytical field and power gates")
    return dict(rows=rows, measurements=measurements, negative_control=dict(
        n=n, max_node_error_K=node_error, cap_out_W=film,
        balance_defect_W=metrics["balance_defect_W"]))


def write_csv(path, rows):
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("runner", type=Path)
    parser.add_argument("--sizes", type=int, nargs="+", default=[4, 8, 16])
    parser.add_argument("--repeats", type=int, default=0,
                        help="Linux: extra fresh processes per case (no export) for timing")
    parser.add_argument("--output", type=Path, help="Directory for CSV and JSON result files")
    args = parser.parse_args()
    if sorted(set(args.sizes)) != args.sizes or not all(2 <= n <= 32 for n in args.sizes):
        parser.error("Choose strictly increasing subdivisions between 2 and 32.")
    if not 0 <= args.repeats <= 20 or (args.repeats and not sys.platform.startswith("linux")):
        parser.error("Choose 0–20 repeats (nonzero repeats require Linux).")
    timer = shutil.which("time") if args.repeats else None
    if args.repeats and not timer:
        parser.error("GNU time is required for --repeats; omit it for verification only.")
    runner = args.runner.resolve()
    version = subprocess.run([str(runner), "--version"], check=True, capture_output=True,
                             text=True, timeout=30).stdout.strip()
    with tempfile.TemporaryDirectory() as temp:
        result = run(runner, Path(temp), args.sizes, args.repeats, timer)
    result.update(runner_version=version, sizes=args.sizes, repeats=args.repeats)
    if args.output:
        args.output.mkdir(parents=True, exist_ok=True)
        write_csv(args.output / "fields.csv", result["rows"])
        if result["measurements"]:
            write_csv(args.output / "measurements.csv", result["measurements"])
        (args.output / "report.json").write_text(json.dumps(result, indent=2, allow_nan=False) + "\n",
                                                encoding="utf-8")
    print(f"{len(result['rows'])} field checks passed; "
          f"{len(result['measurements'])} timed runs; "
          f"wrong-sign control max node error {result['negative_control']['max_node_error_K']:.6g} K")


if __name__ == "__main__":
    main()
