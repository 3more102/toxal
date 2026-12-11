#!/usr/bin/env python3
"""Run the independently checked adaptive clock cases on a pinned Linux CPU."""

import argparse
import csv
import os
from pathlib import Path
import platform
import resource
import time


def run(probe: Path, out: Path, cpu: int, cap: int) -> None:
    if cpu not in os.sched_getaffinity(0):
        raise ValueError("CPU unavailable in the current process affinity")
    out.mkdir()
    cases = [(n, scheme, grid, 1) for n in (16, 32, 51)
             for scheme in ("cn", "be") for grid in ("ordinary", "rounded")]
    cases.extend([(51, "cn", "rounded", 2), (51, "cn", "one-tick", 1)])
    rows = []
    digests = {}
    for n, scheme, grid, repeat in cases:
        start = time.monotonic()
        raw = out / f"{n}-{scheme}-{grid}-{repeat}.csv"
        with raw.open("wb") as sink:
            pid = os.fork()
            if pid == 0:
                try:
                    resource.setrlimit(resource.RLIMIT_AS, (cap, cap))
                    os.sched_setaffinity(0, {cpu})
                    os.dup2(sink.fileno(), 1)
                    os.execv(probe, [str(probe), str(n), scheme, grid])
                finally:
                    os._exit(127)
            _, status, usage = os.wait4(pid, 0)
        wall = time.monotonic() - start
        if os.waitstatus_to_exitcode(status) != 0:
            raise RuntimeError(f"probe failed: {raw.name}")
        with raw.open(newline="") as inp:
            row, = list(csv.reader(inp))
        if grid == "one-tick":
            if len(row) != 5 or row[-1] != "initial_only":
                raise ValueError("negative probe must only publish its initial frame")
            row += [""] * 5
        else:
            if len(row) != 10:
                raise ValueError("missing probe metrics")
            key = n, scheme, grid
            signature = row[5:]
            if repeat > 1 and signature != digests[key]:
                raise ValueError("repeat diagnostic or field fingerprint differs")
            digests[key] = signature
        rows.append(row + [repeat, usage.ru_maxrss, wall])
    with (out / "results.csv").open("w", newline="") as stream:
        w = csv.writer(stream)
        w.writerow(["cells", "nodes", "scheme", "grid", "solver_s_or_negative",
                    "max_error_K", "source_J", "closure_J", "normalized_error",
                    "field_fnv1a64", "repeat", "peak_RSS_KiB", "process_wall_s"])
        w.writerows(rows)
    (out / "run.txt").write_text(
        f"{platform.platform()}\nCPU affinity: {cpu}\nRLIMIT_AS bytes: {cap}\n",
        encoding="utf-8",
    )


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("probe", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--cpu", required=True, type=int)
    parser.add_argument("--cap-mib", type=int, default=1024)
    args = parser.parse_args()
    if args.cap_mib <= 0:
        parser.error("--cap-mib must be positive")
    run(args.probe.resolve(strict=True), args.output, args.cpu, args.cap_mib * 2**20)


if __name__ == "__main__":
    main()
