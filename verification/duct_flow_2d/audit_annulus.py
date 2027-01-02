"""Check analytic pressure, shear, energy and forward recovery for each rate."""
import csv
import itertools
import math
import re
import sys


def require(condition, key):
    if not condition:
        raise ValueError(f"Annulus regression or incomplete data at {key}")


def close(x, y):
    return math.isclose(x, y, rel_tol=1.e-10)


rates = (1.e-10, -2.e-10, 4.e-10, -8.e-10, 1.e-9, -2.e-9, 4.e-9, -8.e-9)
levels = (2, 4, 8, 16)
expected = itertools.product(range(1, 9), levels, (1, 2), ("cg", "jac"), enumerate(rates, 1))
data = csv.DictReader(sys.stdin)
groups = {}
source = None
for case, row in itertools.zip_longest(expected, data):
    require(case is not None and row is not None, "row count")
    ratio, n, p, pc, (k, rate) = case
    key = f"a{ratio}-n{n}-p{p}-{pc}-{k}"
    source = source or row["solver_commit"]
    require(re.fullmatch("[0-9a-f]{40}", source) and row["solver_commit"] == source
            and row["id"] == key and row["pc"] == ("none" if pc == "cg" else "jacobi"), key)
    r = {f: float(v) for f, v in row.items() if f not in ("id", "solver_commit", "pc")}
    require(all(map(math.isfinite, r.values())), key)
    a, b, mu = ratio * .0001, .001, .001
    require(close(r["inner_m"], a) and r["outer_m"] == b and r["mu_Pa_s"] == mu
            and r["rate_m3_s"] == rate and r["n"] == n and r["p"] == p
            and r["dofs"] == (p*n+1)*8*n*p, key)
    h = (b*b-a*a) / math.log(b/a)
    exact = rate * 8 * mu / (math.pi * (b**4 - a**4 - (b*b-a*a)*h))
    drive = r["computed_Pa_m"]
    require(close(r["exact_Pa_m"], exact) and close(r["abs_Pa_m"], abs(drive-exact))
            and close(r["relative"], abs(drive/exact-1)) and drive/exact > 0, key)
    require(close(r["exact_inner_Pa"], exact*(h/a-2*a)/4)
            and close(r["exact_outer_Pa"], exact*(2*b-h/b)/4), key)
    r["inner_error"] = abs(r["inner_Pa"]/r["exact_inner_Pa"] - 1)
    r["outer_error"] = abs(r["outer_Pa"]/r["exact_outer_Pa"] - 1)
    r["power_error"] = abs(r["dissipation_W_m"]/r["work_W_m"] - 1)
    r["rate_error"] = abs(r["forward_rate_m3_s"]/rate - 1)
    # Exact area of the two concentric regular polygons.
    force = drive * 4*n * math.sin(math.pi/(4*n)) * (b*b-a*a)
    r["momentum_error"] = abs(r["defect_N_m"]/force)
    require(close(r["drag_N_m"]+r["defect_N_m"], force) and close(r["work_W_m"], rate*drive)
            and r["power_error"] < 1.e-9 and r["rate_error"] < 1.e-9
            and 0 < r["unit_iterations"] <= 5000
            and 0 <= r["final_residual"]/r["initial_residual"] <= 1.01e-10, key)
    require(min(r["setup_ns"], r["forward_ns"], r["process_peak_KiB"]) > 0 and r["query_ns"] >= 0, key)
    if n == 16:
        require(r["relative"] < (.02 if p == 1 else .002)
                and max(r["inner_error"], r["outer_error"]) < (.25 if p == 1 else .08)
                and r["momentum_error"] < (.1 if p == 1 else .01), key)
    groups.setdefault((p, n), []).append(r)

out = csv.writer(sys.stdout, lineterminator="\n")
metrics = ("relative", "inner_error", "outer_error", "momentum_error", "power_error", "rate_error")
out.writerow(["p", "n", "models", "targets", *("max_" + m for m in metrics),
              "setup_plus_queries_ns", "forward_ns", "process_peak_KiB", "status"])
for p, n in itertools.product((1, 2), levels):
    group = groups[p, n]
    worst = [max(r[m] for r in group) for m in metrics]
    if n > 2:
        for i, m in enumerate(metrics[:4]):
            require(worst[i] < max(r[m] for r in groups[p, n//2]), (p, n, m))
    setup = sum(r["setup_ns"] for r in group[::len(rates)])
    out.writerow([p, n, len(group)//len(rates), len(group), *worst,
                  int(setup+sum(r["query_ns"] for r in group)),
                  int(sum(r["forward_ns"] for r in group)),
                  int(max(r["process_peak_KiB"] for r in group)), "pass"])
