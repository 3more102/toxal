"""Measure paired end-to-end stationary box commands, with and without VTK."""
import argparse
import csv
import hashlib
import io
import json
import math
from pathlib import Path
import platform
import random
from statistics import median
import tempfile
from time import perf_counter_ns

from verify_box_preconditioner_agreement import (CASES, COOL, WARM, PRECONDITIONERS,
                                                  Q_LIMIT, T_LIMIT, fixture)
from verify_thermal_project import invoke, near, read_vtk, require


def run(runner, folder, repeats, seed):
    rng = random.Random(seed)
    results, raw = [], []
    for (_, _, lengths, tensor), grid in zip(CASES, ((8, 5, 4), (24, 12, 8)), strict=True):
        project, vtk = folder / "benchmark.toxal", folder / "field.vtk"
        captured = {}
        for pc in PRECONDITIONERS:
            text, q = fixture(grid, lengths, tensor, pc)
            project.write_text(text, encoding="ascii")
            no_vtk = invoke(runner, "solve", project)
            with_vtk = invoke(runner, "solve", project, "--vtk", vtk)
            require(no_vtk == with_vtk, "VTK export changed the solver summary")
            points, cells, values, flux = read_vtk(vtk)
            require(len(points) == math.prod(n+1 for n in grid) and len(cells) == 6*math.prod(grid),
                    "VTK mesh size does not match the configured grid")
            dt = max(abs(t-(WARM+(COOL-WARM)*p[0]/lengths[0]))
                     for p, t in zip(points, values, strict=True))
            dq = max(math.dist(actual, q) for actual in flux)
            near(dt, 0., T_LIMIT, "Wall temperature before timing")
            near(dq, 0., Q_LIMIT, "Cell flux before timing")
            meta = dict(row.split() for row in no_vtk.splitlines()[1:])
            digest = hashlib.sha256(vtk.read_bytes()).hexdigest()
            captured[pc] = (text, no_vtk, digest, vtk.stat().st_size, int(meta["iterations"]), dt, dq)
            vtk.unlink()
        for repeat in range(repeats):
            order = list(PRECONDITIONERS)
            rng.shuffle(order)
            for pc in order:
                text, summary, digest, size, iterations, _, _ = captured[pc]
                project.write_text(text, encoding="ascii")
                modes = [False, True]
                rng.shuffle(modes)
                elapsed = {}
                for export in modes:
                    extra = ("--vtk", vtk) if export else ()
                    started = perf_counter_ns()
                    report = invoke(runner, "solve", project, *extra)
                    elapsed[export] = (perf_counter_ns()-started)/1e6
                    require(report == summary, "Timing run changed native results")
                    if export:
                        require(vtk.stat().st_size == size and hashlib.sha256(vtk.read_bytes()).hexdigest() == digest,
                                "Timing run changed exported field")
                        vtk.unlink()
                    else:
                        require(not vtk.exists(), "Solve-only command produced a VTK")
                raw.append(dict(grid="x".join(map(str, grid)), cells=6*math.prod(grid), repeat=repeat+1,
                                preconditioner=pc, first="export" if modes[0] else "solve", iterations=iterations,
                                solve_ms=elapsed[False], with_vtk_ms=elapsed[True],
                                paired_vtk_delta_ms=elapsed[True]-elapsed[False], vtk_bytes=size))
        for pc in PRECONDITIONERS:
            rows = [r for r in raw if r["grid"] == "x".join(map(str, grid)) and r["preconditioner"] == pc]
            results.append({k: rows[0][k] for k in ("grid", "cells", "preconditioner", "iterations", "vtk_bytes")}
                           | {"max_error_K": captured[pc][-2], "max_flux_error_W_m2": captured[pc][-1]}
                           | {f"median_{k}": median(r[k] for r in rows)
                              for k in ("solve_ms", "with_vtk_ms", "paired_vtk_delta_ms")})
    return results, raw


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("runner", type=Path)
    parser.add_argument("--repeats", type=int, default=7)
    parser.add_argument("--seed", type=int, default=2112)
    parser.add_argument("--csv", type=Path, help="Optional raw paired observations")
    args = parser.parse_args()
    if not 3 <= args.repeats <= 101:
        parser.error("--repeats must be between 3 and 101")
    binary = args.runner.resolve(strict=True)
    with tempfile.TemporaryDirectory() as tmp:
        results, raw = run(binary, Path(tmp), args.repeats, args.seed)
    if args.csv:
        csv_data = io.StringIO(newline="")
        writer = csv.DictWriter(csv_data, fieldnames=raw[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(raw)
        with args.csv.open("x", encoding="ascii", newline="") as stream:
            stream.write(csv_data.getvalue())
    print(json.dumps({"platform": platform.system()+" "+platform.machine(),
                      "runner_sha256": hashlib.sha256(binary.read_bytes()).hexdigest(),
                      "seed": args.seed, "pairs": len(raw), "measured_processes": 2*len(raw),
                      "scope": "Process launch, model solve and report; optional VTK generation and write. "
                               "No fsync, independently timed stage or desktop parsing.",
                      "cases": results}, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
