#!/usr/bin/env python3
"""Linux-only, isolated Toxal capacity and grouped-secant qualification."""
import argparse
import csv
import hashlib
from math import isfinite
import os
from pathlib import Path
import resource
import signal
from time import monotonic

CAP = 768 * 1024**2

def run(exe, n, mode, log, cpu, dense_knots=False):
    started = monotonic()
    pid = os.fork()
    if not pid:
        try:
            os.sched_setaffinity(0, {cpu})
            resource.setrlimit(resource.RLIMIT_AS, (CAP, CAP))
            for fd, ext in ((1, "csv"), (2, "log")):
                with log.with_suffix(f".{ext}").open("wb") as stream:
                    os.dup2(stream.fileno(), fd)
            signal.alarm(300)
            prefix = "dense-" if dense_knots else ""
            os.execv(exe, [str(exe), str(n), f"--{prefix}{mode}-capacity"])
        except (OSError, ValueError) as exc:
            os.write(2, str(exc).encode())
            os._exit(125)
    _, status, usage = os.wait4(pid, 0)
    elapsed = monotonic() - started
    if os.waitstatus_to_exitcode(status) != 0:
        raise RuntimeError(f"{mode} failed (wait status {status}); inspect {log}.log")
    return elapsed, usage.ru_maxrss

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("exe", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--cpu", type=int, required=True)
    parser.add_argument("--n", type=int, default=46)
    parser.add_argument("--dense-knots", action="store_true")
    parser.add_argument("--grouped-secant", action="store_true",
                        help="compare sampled dense-table solves with sequential vs grouped secants")
    parser.add_argument("--pairs", type=int, choices=(2, 4), default=2)
    args = parser.parse_args()
    if args.dense_knots and not 2 <= args.n <= 24:
        parser.error("dense knots require an explicit --n between 2 and 24")
    if args.grouped_secant and not args.dense_knots:
        parser.error("grouped secants require --dense-knots")
    improved = "grouped" if args.grouped_secant else "hybrid"
    comparison_mode = "compare-grouped" if args.grouped_secant else "compare"
    exe = args.exe.resolve(strict=True)
    args.output.mkdir()
    with (args.output / "paired.csv").open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(("cells_per_axis", "tets", "free_nodes", "pair", "path", "wall_seconds",
                         "rss_kib", "capacity_seconds", "analytic_cell_passes", "sampled_cell_passes",
                         "scientific_sha256"))
        n = args.n
        fingerprints = {}
        orders = (("sampled", improved), (improved, "sampled"))
        for i in range(args.pairs):
            modes = orders[i % 2]
            for mode in modes:
                log = args.output / f"pair-{i}-{mode}"
                elapsed, rss = run(exe, n, mode, log, args.cpu, args.dense_knots)
                science = log.with_suffix(".csv").read_bytes()
                digest = hashlib.sha256(science).hexdigest()
                if fingerprints.setdefault(mode, digest) != digest:
                    raise RuntimeError(f"{mode} results were not byte identical across pairs")
                capacity = next(row.split(",")[1] for row in log.with_suffix(".log").read_text().splitlines()
                                if row.startswith("capacity_seconds,"))
                terms = next(row.split(",") for row in science.decode().splitlines()
                             if row.startswith("capacity_paths,"))
                writer.writerow((n, 6*n**3, n*(n+1)**2, i, mode, f"{elapsed:.8f}",
                                 rss, capacity, terms[3], terms[4], digest))
                stream.flush()
                print(f"{mode} pair {i}: {elapsed:.3f}s {rss} KiB", flush=True)
    run(exe, n, comparison_mode, args.output / "compare", args.cpu, args.dense_knots)
    comparison = (args.output / "compare.csv").read_text()
    rows = comparison.splitlines(keepends=True)
    if len(rows) != 5 or not rows[-1].startswith("capacity_comparison,"):
        raise RuntimeError("direct comparison did not produce its four science rows and bound")
    for start, mode in ((0, "sampled"), (2, improved)):
        paired = hashlib.sha256("".join(rows[start:start+2]).encode()).hexdigest()
        if paired != fingerprints[mode]:
            raise RuntimeError(f"{mode} comparison and standalone runs disagreed")
        if args.dense_knots:
            paths = rows[start+1].split(",")
            if int(paths[3]) != 0 or int(paths[4]) <= 0:
                raise RuntimeError("dense fixture did not exercise the all-fallback path")
        if (args.grouped_secant and n == 24) or n == 46:
            science = rows[start].split(",")
            paths = rows[start+1].split(",")
            nodal_limit, gradient_limit = (5e-4, .015) if n == 46 else (1e-3, .021)
            metrics = [(science[3], nodal_limit), (science[4], 2e-5), (science[5], 2e-8),
                       (science[7], 2e-8), (paths[5], gradient_limit)]
            if not all(isfinite(float(value)) and 0 <= float(value) < limit
                       for value, limit in metrics):
                raise RuntimeError(f"{mode} missed a scale accuracy or independent energy gate")
    print(comparison, end="")

if __name__ == "__main__":
    main()
