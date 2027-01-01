"""Validate the rectangular duct campaign and write a compact CSV to stdout."""
import csv
import itertools
import math
import statistics
import sys

levels = (3, 4, 5, 6, 7, 8, 10, 12, 16, 20)
pcs = ("none", "jacobi", "ic0")
geometry = list(itertools.product((1 + i / 8 for i in range(112)), (0., .35, .7)))
rows = {}
for r in csv.DictReader(sys.stdin):
    k = (float(r["aspect"]), float(r["grade"]), int(r["n"]), int(r["order"]), r["pc"])
    if k in rows or not all(math.isfinite(float(v)) for field, v in r.items() if field != "pc"):
        raise ValueError(f"duplicate or nonfinite result at {k}")
    rows[k] = {key: float(v) for key, v in r.items() if key != "pc"}

expected = {(a, g, n, p, pc) for (a, g), n, p, pc in itertools.product(geometry, levels, (1, 2), pcs)}
if rows.keys() != expected:
    raise ValueError("Unexpected, incomplete or missing parameter matrix")
for (a, g, n, p, pc), r in rows.items():
    if not (r["flow"] > 0 and r["energy_error"] > 0 and r["residual_rel"] <= 1.01e-10
            and r["power_imbalance_rel"] < 1.e-9 and r["dofs"] == (p*n+1)**2
            and abs(r["flow"] / rows[a, g, n, p, "none"]["flow"] - 1) < 1.e-9):
        raise ValueError(f"solver or conservation regression at {(a,g,n,p,pc)}")
    if n == 20 and not (r["rel_error"] < (.03 if p == 1 else .002)
                        and r["rel_error"] < rows[a, g, 10, p, pc]["rel_error"]):
        raise ValueError(f"refinement regression at {(a,g,n,p,pc)}")

out = csv.writer(sys.stdout, lineterminator="\n")
out.writerow(["order", "n", "pc", "count", "median_iterations", "max_iterations",
              "median_rel_error", "max_rel_error", "max_residual_rel", "max_power_imbalance_rel"])
for p, n, pc in itertools.product((1, 2), levels, pcs):
    group = [rows[a, g, n, p, pc] for a, g in geometry]
    iterations = [int(r["iterations"]) for r in group]
    errors = [r["rel_error"] for r in group]
    out.writerow([p, n, pc, len(group), statistics.median(iterations), max(iterations),
                  statistics.median(errors), max(errors), max(r["residual_rel"] for r in group),
                  max(r["power_imbalance_rel"] for r in group)])
