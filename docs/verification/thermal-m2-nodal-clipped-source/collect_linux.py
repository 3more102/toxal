"""Measure the actual solver probe in fresh, pinned Linux processes."""
import argparse
import csv
import hashlib
import os
import resource
import subprocess
import tempfile
import time
from pathlib import Path


MODES = ("cell", "nodal")
HEADER = ("n", "tetrahedra", "nodes", "mode", "source_payload_bytes", "analytic_source_J", "source_J",
          "source_error_J", "heat_content_J", "balance_J", "cg_iterations", "field_sha256")


def measure(exe, cpu, n, mode):
    with tempfile.TemporaryDirectory() as temp, tempfile.TemporaryFile(mode="w+b") as output:
        field = Path(temp) / "temperature.bin"
        start = time.perf_counter()
        child = os.fork()
        if child == 0:
            try:
                os.sched_setaffinity(0, {cpu})
                cap = 768 * (1 << 20)
                resource.setrlimit(resource.RLIMIT_AS, (cap, cap))
                os.dup2(output.fileno(), 1)
                os.execvp(exe, [exe, str(n), mode, str(field)])
            except BaseException:
                os._exit(127)
        _, status, usage = os.wait4(child, 0)
        elapsed = time.perf_counter() - start
        if os.waitstatus_to_exitcode(status) != 0:
            raise subprocess.CalledProcessError(os.waitstatus_to_exitcode(status),
                                                [exe, str(n), mode, str(field)])
        output.seek(0)
        return output.read().decode().strip(), field.read_bytes(), elapsed, usage.ru_maxrss


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("probe")
    parser.add_argument("cpu", type=int)
    parser.add_argument("output_prefix")
    args = parser.parse_args()
    measurements, science = [], {}
    for n in (24, 48, 64):
        reference_field = reference_ledger = None
        repeats = 2 if n <= 24 else 4
        for run in range(repeats):
            for mode in MODES if run % 2 == 0 else reversed(MODES):
                line, field, seconds, rss = measure(args.probe, args.cpu, n, mode)
                values = line.split(",")
                if len(field) != 8 * int(values[2]):
                    raise RuntimeError("Missing or incomplete f64 temperature field")
                ledger = tuple(values[5:])
                if reference_field is None:
                    reference_field, reference_ledger = field, ledger
                if field != reference_field or ledger != reference_ledger:
                    raise RuntimeError(f"Different temperature field or ledger at n={n}, {mode}")
                line += "," + hashlib.sha256(field).hexdigest()
                key = (n, mode)
                if science.setdefault(key, line) != line:
                    raise RuntimeError(f"Nondeterministic scientific output for {key}")
                measurements.append((n, run + 1, mode, f"{seconds:.6f}", rss))
    with open(args.output_prefix + "-science.csv", "w", newline="") as file:
        file.write(",".join(HEADER) + "\n")
        for row in science.values():
            file.write(row + "\n")
    with open(args.output_prefix + "-timings.csv", "w", newline="") as file:
        writer = csv.writer(file, lineterminator="\n")
        writer.writerow(("n", "run", "mode", "whole_process_wall_seconds", "max_rss_KiB"))
        writer.writerows(measurements)


if __name__ == "__main__":
    main()
