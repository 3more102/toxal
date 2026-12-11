"""Measure the actual solver probe in fresh, pinned Linux processes."""
import argparse
import csv
import os
import resource
import subprocess
import tempfile
import time


MODES = ("degree2", "degree3", "clip")
HEADER = ("n", "tetrahedra", "nodes", "mode", "analytic_source_J", "source_J",
          "source_error_J", "heat_content_J", "balance_J", "cg_iterations")


def measure(exe, cpu, n, mode):
    with tempfile.TemporaryFile(mode="w+b") as output:
        start = time.perf_counter()
        child = os.fork()
        if child == 0:
            try:
                os.sched_setaffinity(0, {cpu})
                cap = 768 * (1 << 20)
                resource.setrlimit(resource.RLIMIT_AS, (cap, cap))
                os.dup2(output.fileno(), 1)
                os.execvp(exe, [exe, str(n), mode])
            except BaseException:
                os._exit(127)
        _, status, usage = os.wait4(child, 0)
        elapsed = time.perf_counter() - start
        if os.waitstatus_to_exitcode(status) != 0:
            raise subprocess.CalledProcessError(os.waitstatus_to_exitcode(status),
                                                [exe, str(n), mode])
        output.seek(0)
        return output.read().decode().strip(), elapsed, usage.ru_maxrss


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("probe")
    parser.add_argument("cpu", type=int)
    parser.add_argument("output_prefix")
    args = parser.parse_args()
    measurements, science = [], {}
    for n in (3, 12, 24, 48):
        for run in range(2):
            for mode in MODES if run == 0 else reversed(MODES):
                line, seconds, rss = measure(args.probe, args.cpu, n, mode)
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
