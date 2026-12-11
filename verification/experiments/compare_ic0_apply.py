#!/usr/bin/env python3
"""Matched-process, drift-balanced IC(0) microbenchmark; not a transient solver benchmark."""
import argparse
import json
import os
from pathlib import Path
import platform
from statistics import median
import subprocess


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("baseline", type=Path)
    ap.add_argument("candidate", type=Path)
    ap.add_argument("--side", type=int, default=64)
    ap.add_argument("--repeats", type=int, default=40)
    ap.add_argument("--pairs", type=int, default=8)
    ap.add_argument("--cpu", type=int, help="pin both binaries to a single allowed Linux CPU")
    args = ap.parse_args()
    if args.pairs < 2 or args.pairs > 32 or args.pairs % 2:
        ap.error("--pairs must be even and between 2 and 32")
    if args.cpu is not None:
        os.sched_setaffinity(0, {args.cpu})
    observations = []
    ratios = []
    signatures = set()
    for pair in range(args.pairs):
        durations = {}
        for name in (("baseline", "candidate") if pair % 2 == 0 else ("candidate", "baseline")):
            command = [str(getattr(args, name).resolve()), str(args.side), str(args.repeats)]
            proc = subprocess.run(command, capture_output=True, text=True, check=True, timeout=180)
            result = json.loads(proc.stdout)
            if (result["apply_seconds"] <= 0 or result["n"] != args.side**3
                    or result["repeats"] != args.repeats
                    or not 0 <= result["max_abs_LLt_residual"] < 2e-13):
                raise ValueError("invalid timing, workload or residual")
            signatures.add((result["digest"], result["fma"], result["compact"]))
            if len(signatures) != 1:
                raise ValueError("factor output digest or kernel selection mismatch")
            observations.append(dict(pair=pair + 1, variant=name, **result))
            durations[name] = result["apply_seconds"]
        ratios.append(durations["candidate"] / durations["baseline"])
    data = {"host": platform.platform(), "cpu": args.cpu, "side": args.side,
            "observations": observations, "paired_candidate_over_baseline": ratios,
            "median_ratio": median(ratios), "candidate_faster_pairs": sum(r < 1 for r in ratios)}
    print(json.dumps(data, indent=2))


if __name__ == "__main__":
    main()
