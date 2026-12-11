#!/usr/bin/env python3
"""Paired numerical and resource check for bounded LRU policies (Linux)."""
import argparse
import csv
import statistics
import os
import shutil
import signal
import tempfile
import time

FIELDS = (
    "mode,n,cells,solver_s,accepted,rejected,substeps,matrices,factors,"
    "generated_j,max_k,source_j,storage_j,outward_j,closure_j,cell_j,digest"
).split(",")
EXPECTED_BUILDS = {0: 10, 1: 9, 2: 9, 3: 7, 4: 7, 5: 5}
IGNORED = {"solver_s", "matrices", "factors"}

def run(binary, cpu, n, mode, slots, limit_kib):
    with tempfile.TemporaryFile(mode="w+") as stdout, tempfile.TemporaryFile(mode="w+") as stderr:
        bash = shutil.which("bash")
        if bash is None:
            raise RuntimeError("bash is required to apply the child address-space limit")
        cmd = [
            bash, "-c", 'ulimit -Sv "$1" || exit; shift; exec "$@"', "_",
            str(limit_kib), "taskset", "-c", str(cpu), os.path.abspath(binary),
            str(n), mode, str(slots),
        ]
        start = time.monotonic()
        pid = os.posix_spawn(
            bash, cmd, os.environ,
            file_actions=[
                (os.POSIX_SPAWN_DUP2, stdout.fileno(), 1),
                (os.POSIX_SPAWN_DUP2, stderr.fileno(), 2),
            ],
        )
        while True:
            done, status, usage = os.wait4(pid, os.WNOHANG)
            wall = time.monotonic() - start
            if done:
                break
            if wall >= 180:
                os.kill(pid, signal.SIGKILL)
                os.waitpid(pid, 0)
                raise TimeoutError(f"Case exceeded 180 seconds: {n=}, {mode=}, {slots=}")
            time.sleep(.01)
        if os.waitstatus_to_exitcode(status) != 0:
            stderr.seek(0)
            raise RuntimeError(f"Case failed: {n=}, {mode=}, {slots=}: {stderr.read()}")
        stdout.seek(0)
        values = dict(zip(FIELDS, stdout.read().strip().split(","), strict=True))
    if any(int(values[key]) != EXPECTED_BUILDS[slots] for key in ("matrices", "factors")):
        raise ValueError(f"Unexpected build counts: {n=}, {mode=}, {slots=}, {values=}")
    return values | {"slots": slots, "elapsed_s": f"{wall:.5f}", "peak_rss_kib": usage.ru_maxrss}

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary")
    parser.add_argument("--csv", required=True)
    parser.add_argument("--cpu", type=int, default=8)
    parser.add_argument("--limit-kib", type=int, default=786432)
    args = parser.parse_args()
    with open(args.csv, "w", newline="") as output:
        writer = csv.DictWriter(
            output,
            fieldnames=["repeat", "slots", "peak_rss_kib", "elapsed_s", *FIELDS],
        )
        writer.writeheader()
        for n, mode, repetitions, policies in (
            (24, "be", 1, (0, 1, 2, 3, 4, 5)),
            (48, "cn", 4, (2, 3, 5)),
            (80, "cn", 3, (2, 3, 5)),
        ):
            ref = None
            grouped = {slots: [] for slots in policies}
            for i in range(repetitions):
                # Each policy occupies each run position once per cycle.
                order = policies[i % len(policies):] + policies[:i % len(policies)]
                for slots in order:
                    row = run(args.binary, args.cpu, n, mode, slots, args.limit_kib)
                    identity = {key: row[key] for key in FIELDS if key not in IGNORED}
                    if ref is not None and ref != identity:
                        raise ValueError(f"Numerical result changed with cache policy: {row}")
                    ref = identity
                    grouped[slots].append(row)
                    writer.writerow({"repeat": i + 1} | row)
                    output.flush()
            for slots, rows in grouped.items():
                med_time = statistics.median(float(r["solver_s"]) for r in rows)
                med_mem = statistics.median(int(r["peak_rss_kib"]) for r in rows)
                print(f"{n} {mode} slots={slots} runs={len(rows)} "
                      f"median_s={med_time:.9f} median_rss_kib={med_mem} "
                      f"hash={rows[0]['digest']}", flush=True)
            if 2 in grouped and repetitions > 1:
                for slots in (3, 5):
                    paired = [
                        100 * (1 - float(row["solver_s"]) / float(base["solver_s"]))
                        for row, base in zip(grouped[slots], grouped[2], strict=True)
                    ]
                    print(f"{n} {mode} slots={slots} median_paired_gain="
                          f"{statistics.median(paired):.4f}% "
                          f"wins={sum(delta > 0 for delta in paired)}/{len(paired)}", flush=True)

if __name__ == "__main__":
    main()
