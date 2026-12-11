#!/usr/bin/env python3
"""Compare thermal witnesses linked against two Release solver libraries."""
import argparse
import csv
import hashlib
import json
import os
from pathlib import Path
import resource
import statistics
import subprocess

from check_thermal_m1_progress import inspect_cg, inspect_ledger, inspect_phases, inspect_progress

SCALES = {"wide": (64, 32), "huge": (128, 64), "frontier": (128, 208)}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("baseline", type=Path)
    parser.add_argument("candidate", type=Path)
    parser.add_argument("out", type=Path)
    parser.add_argument("--scale", choices=SCALES, default="wide")
    parser.add_argument("--steps", type=int, default=2)
    parser.add_argument("--repeats", type=int, default=3)
    parser.add_argument("--cap-mib", type=int, default=6500)
    parser.add_argument("--cg-breakdown", action="store_true")
    a = parser.parse_args()
    if not (1 <= a.steps <= 4 and 1 <= a.repeats <= 8 and 512 <= a.cap_mib <= 32768):
        parser.error("invalid bounded experiment settings")
    x, z = SCALES[a.scale]
    cells = 6*x*x*z
    frame = 8*(x+1)**2*(z+1)
    reference = {}
    paths = {"before": a.baseline.resolve(), "after": a.candidate.resolve()}
    samples = {name: [] for name in paths}
    affinity = os.sched_getaffinity(0)
    cpu = min(affinity)
    env = {k: v for k, v in os.environ.items() if k not in (
        "TOXAL_STATIC_MATERIALS", "TOXAL_CG_ITERATION_CAP", "TOXAL_CAPACITY_MEMORY_CSV",
        "TOXAL_ENDURANCE_CG_TIMINGS")}
    env.update(OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1",
               TOXAL_ENDURANCE_PHASES="step.phases", TOXAL_ENDURANCE_PROGRESS="step.progress")
    if a.cg_breakdown:
        env["TOXAL_ENDURANCE_CG_TIMINGS"] = "step.cg"
    cap = a.cap_mib * (1 << 20)

    def set_cap():
        resource.setrlimit(resource.RLIMIT_AS, (cap, cap))

    a.out.mkdir()
    os.sched_setaffinity(0, {cpu})
    try:
        for i in range(a.repeats):
            order = list(paths) if i % 2 == 0 else list(reversed(paths))
            for name in order:
                run = a.out / f"{name}-{i+1}"
                run.mkdir()
                trace, ledger = run / "state.trace", run / "steps.ledger"
                with (run / "stdout.csv").open("w") as out, (run / "stderr.txt").open("w") as err:
                    subprocess.run([paths[name], "100000000", "moving", a.scale, trace.name,
                                    str(a.steps), "--ledger", ledger.name], cwd=run, env=env,
                                   stdout=out, stderr=err, check=True, preexec_fn=set_cap)
                with (run / "step.progress").open(newline="") as f:
                    frames, elapsed, done = inspect_progress(csv.reader(f), trace.stat().st_size,
                                                            frame, steps=a.steps, minimum=0)
                if not done or frames != a.steps+1:
                    raise ValueError("insufficient accepted fields")
                with ledger.open(newline="") as f:
                    inspect_ledger(csv.reader(f), a.steps, full=True)
                with (run / "step.phases").open(newline="") as f:
                    times = inspect_phases(csv.reader(f), a.steps, full=True, elapsed=elapsed)
                breakdown = None
                if a.cg_breakdown:
                    with (run / "step.cg").open(newline="") as detail, (run / "step.phases").open(newline="") as outer:
                        breakdown = inspect_cg(csv.reader(detail), csv.reader(outer), a.steps, full=True)
                with (run / "stdout.csv").open(newline="") as f:
                    row = next(csv.reader(f))
                if int(row[0]) != cells or row[3] != "pass":
                    raise ValueError("independent witness failed")
                for file in (trace, ledger):
                    with file.open("rb") as f:
                        digest = hashlib.file_digest(f, "sha256").hexdigest()
                    if reference.setdefault(file.name, digest) != digest:
                        raise ValueError(f"changed numerical result: {file.name}")
                # Preserve compact audit artifacts and hashes, not duplicate bulk traces.
                trace.unlink()
                samples[name].append({
                    "solver_s": elapsed, "witness_s": float(row[-3]), "rss_kib": int(row[-2]),
                    "virtual_kib": int(row[-1]), "iterations": int(row[5]), "phases_s": times,
                    "cg_breakdown": breakdown,
                })
                print(name, i+1, f"solver={elapsed:.6f}s linear={times['linear_s']:.6f}s", flush=True)
    finally:
        os.sched_setaffinity(0, affinity)

    report = {"scale":a.scale, "cells":cells, "steps":a.steps, "cpu":cpu, "cap_mib":a.cap_mib,
              "hashes":reference, "runs":samples, "median":{}}
    for name, runs in samples.items():
        report["median"][name] = {
            "solver_s": statistics.median(r["solver_s"] for r in runs),
            "linear_s": statistics.median(r["phases_s"]["linear_s"] for r in runs),
            "rss_kib": statistics.median(r["rss_kib"] for r in runs),
        }
        if a.cg_breakdown:
            report["median"][name]["cg_breakdown_s"] = {
                stage: statistics.median(r["cg_breakdown"][stage] for r in runs)
                for stage in ("setup_s","matvec_s","preconditioner_s")
            }
    (a.out/"report.json").write_text(json.dumps(report,indent=2)+"\n", encoding="ascii")


if __name__ == "__main__":
    main()
