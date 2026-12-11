#!/usr/bin/env python3
"""Compare restarted GMRES buffer allocations on a pinned Linux CPU."""
import argparse
import csv
import hashlib
import json
import os
from pathlib import Path
import statistics
import subprocess

def trial(binary, cpu, side, repeats, restart, stem):
    trace = stem.with_suffix(".trace")
    csv_path = stem.with_suffix(".csv")
    error_path = stem.with_suffix(".err")
    command = ["taskset", "-c", str(cpu), str(binary), str(side), str(repeats), str(trace), str(restart)]
    # wait4 returns the individual child peak, not the maximum across earlier trials.
    with csv_path.open("w") as output, error_path.open("w") as errors:
        with subprocess.Popen(command, stdout=output, stderr=errors) as child:
            _, status, usage = os.wait4(child.pid, 0)
            child.returncode = os.waitstatus_to_exitcode(status)
            if child.returncode != 0:
                raise subprocess.CalledProcessError(child.returncode, command,
                                                    stderr=error_path.read_text())
    rows = list(csv.DictReader(csv_path.read_text().splitlines()))
    if [row["mode"] for row in rows] != ["0", "1"]:
        raise SystemExit("Missing none/Jacobi trial")
    return dict(rows=rows, whole_process_peak_rss_kib=usage.ru_maxrss,
                trace_sha256=hashlib.sha256(trace.read_bytes()).hexdigest())

def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("baseline", type=Path)
    p.add_argument("candidate", type=Path)
    p.add_argument("output", type=Path)
    p.add_argument("--cpu", type=int, default=min(os.sched_getaffinity(0)))
    p.add_argument("--pairs", type=int, default=8)
    p.add_argument("--side", type=int, default=384)
    p.add_argument("--repeats", type=int, default=16)
    p.add_argument("--restart", type=int, default=12)
    a = p.parse_args()
    if a.pairs < 2 or a.cpu not in os.sched_getaffinity(0):
        p.error("Need at least two pairs and one available logical CPU")
    variants = {"baseline": a.baseline.resolve(), "candidate": a.candidate.resolve()}
    a.output.mkdir()
    series = []
    for k in range(a.pairs):
        order = list(variants)[::1 if k % 2 == 0 else -1]
        pair = {key: trial(variants[key], a.cpu, a.side, a.repeats, a.restart, a.output / f"{k+1}-{key}")
                for key in order}
        baseline, candidate = pair["baseline"], pair["candidate"]
        if baseline["trace_sha256"] != candidate["trace_sha256"] or (
            series and baseline["trace_sha256"] != series[0]["baseline"]["trace_sha256"]
        ):
            raise SystemExit("Solver output changed across paired or repeated runs")
        for before, after in zip(baseline["rows"], candidate["rows"], strict=True):
            for key in ("mode", "unknowns", "repetitions", "success_iterations",
                        "max_solution_error", "independent_residual"):
                if before[key] != after[key]:
                    raise SystemExit(f"Numerical column mismatch: {key}")
            count = int(after["large_allocations"])
            if count % a.repeats or not 0 < 2 * count < int(before["large_allocations"]):
                raise SystemExit("Candidate did not keep fixed workspace allocation count")
        series.append(dict(order=order, **pair))
    metrics = {}
    for index, mode in enumerate(("none", "jacobi")):
        metric = {}
        for key in ("baseline", "candidate"):
            rows = [x[key]["rows"][index] for x in series]
            metric[key] = {
                "median_seconds": statistics.median(float(row["seconds"]) for row in rows),
                "large_allocations_per_solve": statistics.median(int(row["large_allocations"]) for row in rows) / a.repeats,
                "large_allocated_bytes_per_solve": statistics.median(int(row["large_bytes"]) for row in rows) / a.repeats,
                "median_sampled_rss_kib": statistics.median(int(row["rss_max_kib"]) for row in rows),
            }
        deltas = [float(x["candidate"]["rows"][index]["seconds"]) /
                  float(x["baseline"]["rows"][index]["seconds"]) - 1. for x in series]
        metric["median_paired_relative_time_change"] = statistics.median(deltas)
        metric["candidate_won_pairs"] = sum(x < 0 for x in deltas)
        metrics[mode] = metric
    peak_rss = {key: statistics.median(x[key]["whole_process_peak_rss_kib"] for x in series)
                for key in variants}
    print(json.dumps(dict(cpu=a.cpu, unknowns=a.side**2, repeats=a.repeats,
                          pair_count=a.pairs, restart=a.restart, whole_process_median_peak_rss_kib=peak_rss, metrics=metrics, pairs=series), indent=2))

if __name__ == "__main__":
    main()
