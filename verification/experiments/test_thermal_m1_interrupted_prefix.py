#!/usr/bin/env python3
"""Interrupt a disposable witness, then compare its audited prefix to smoke."""
import argparse
import csv
import os
import signal
import subprocess
import time
from pathlib import Path

from check_thermal_m1_progress import inspect_ledger, inspect_progress


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("smoke", type=Path, help="Completed current M1 smoke directory")
    parser.add_argument("output", type=Path, help="New test directory")
    args = parser.parse_args()
    smoke = args.smoke.resolve(strict=True)
    assert "SMOKE_OK_ONLY" in (smoke / "status.txt").read_text().splitlines()
    args.output.mkdir()
    output = args.output.resolve(strict=True)
    progress = output / "partial.progress"
    trace = output / "partial.trace"
    ledger = output / "partial.ledger"
    command = [str(smoke / "solve"), "100000000", "moving", "wide",
               trace.name, "8", "--ledger", ledger.name]
    env = dict(os.environ, TOXAL_ENDURANCE_PROGRESS=progress.name)
    for name in ("TOXAL_CG_ITERATION_CAP", "TOXAL_STATIC_MATERIALS",
                 "TOXAL_CAPACITY_MEMORY_CSV"):
        env.pop(name, None)
    stop_at = time.monotonic() + 120
    with (output / "partial.stdout").open("wb") as stdout, (output / "partial.stderr").open("wb") as stderr:
        process = subprocess.Popen(command, cwd=output, env=env, stdout=stdout, stderr=stderr)
        try:
            while process.poll() is None and time.monotonic() < stop_at:
                if progress.exists() and any(
                    line.startswith("field,2,") and line.endswith("\n")
                    for line in progress.read_text().splitlines(keepends=True)
                ):
                    process.terminate()
                    break
                time.sleep(.025)
            assert process.wait(timeout=5) == -signal.SIGTERM, "Witness was not interrupted"
        finally:
            if process.poll() is None:
                process.kill()
                process.wait()

    frame = 65 * 65 * 33 * 8
    progress_lines = progress.read_text().splitlines(keepends=True)
    if progress_lines and not progress_lines[-1].endswith("\n"):
        progress_lines.pop()
    frames, seconds, returned = inspect_progress(iter(csv.reader(progress_lines)),
                                                trace.stat().st_size, frame)
    assert 3 <= frames <= 5 and not returned, "Unexpected interrupted marker sequence"
    with ledger.open(newline="") as rows:
        accepted = inspect_ledger(csv.reader(rows), frames-1, full=False)
    expected_trace = smoke / "full.trace"
    with trace.open("rb") as actual, expected_trace.open("rb") as expected:
        for _ in range(frames):
            assert actual.read(frame) == expected.read(frame), "Interrupted field mismatch"
    assert ledger.read_bytes().splitlines()[:accepted] == \
        (smoke / "full.ledger").read_bytes().splitlines()[:accepted], "Interrupted ledger mismatch"
    print(f"Interrupted witness: {frames} exact field frames, {accepted} exact ledger rows, "
          f"{seconds:.6f} solver seconds, no return marker")


if __name__ == "__main__":
    main()
