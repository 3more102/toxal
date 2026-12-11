#!/usr/bin/env python3
"""Audit streamed endurance evidence without crediting a process interruption."""
import argparse
import csv
import math
from pathlib import Path

from thermal_m1_trace_evidence import audit as audit_bounded_trace

HEADER = ["type", "index", "physical_time", "solver_seconds",
          "field_max_error", "wall_energy_error"]


def check(condition, error):
    if not condition:
        raise ValueError(error)


def inspect_progress(rows, trace_size, frame_size, *, steps=None, minimum=None):
    check(frame_size > 0, "Frame size must be positive")
    check(next(rows, None) == HEADER, "Unexpected progress schema")
    check((steps is None) == (minimum is None), "Full audit requires both acceptance thresholds")
    check(steps is None or (steps > 0 and math.isfinite(minimum) and minimum >= 0),
          "Invalid full-audit thresholds")
    frames, last, returned = 0, 0., False
    for row in rows:
        check(len(row) == len(HEADER) and not returned, "Incorrect order or progress row width")
        kind, index_s, t_s, seconds_s, field_s, wall_s = row
        i = int(index_s)
        t, seconds, field, wall = map(float, (t_s, seconds_s, field_s, wall_s))
        check(all(math.isfinite(x) for x in (t, seconds, field, wall)), "Nonfinite progress")
        check(seconds >= last and t == .25+i*.125, "Invalid solver or physical time")
        check(0 <= field <= 2e-7 and 0 <= wall <= 1e-6, "Independent field or wall-energy gate failed")
        if kind == "field":
            check(i == frames, "Missing or repeated frame")
            frames += 1
        else:
            check(kind == "return" and frames >= 2 and i == frames-1, "Invalid solver-return marker")
            returned = True
        last = seconds
    check(trace_size >= frames*frame_size, "Progress claims fields absent from trace")
    if steps is not None:
        check(returned and frames == steps+1 and trace_size == frames*frame_size,
              "Incomplete full-run evidence")
        check(last >= minimum, f"Only {last:.6f} solver seconds, require {minimum}")
    return frames, last, returned


def inspect_ledger(rows, accepted, *, full):
    """Check only rows paired with committed field markers during a prefix."""
    rows = iter(rows)
    for i in range(1, accepted + 1):
        row = next(rows, None)
        check(row is not None and len(row) == 11, "Missing or malformed accepted ledger row")
        t, heat, source, neumann, robin, reaction, balance = map(float, row[:7])
        iterations = int(row[7])
        residual, initial, wall = map(float, row[8:])
        check(all(math.isfinite(x) for x in
                  (t, heat, source, neumann, robin, reaction, balance, residual, initial, wall)),
              "Nonfinite accepted ledger row")
        check(t == .25 + i*.125, "Accepted ledger time does not match field")
        expected_wall = -.125*.125*(40+20*(t-.0625))
        check(abs(balance) <= 1e-6 and neumann == 0. and
              abs(wall-expected_wall) <= 1e-6 and abs(reaction-expected_wall) <= 1e-6 and
              abs(robin+expected_wall) <= 1e-6, "Accepted ledger misses heat-balance/wall gate")
        check(0 <= iterations <= 4000 and initial >= 0 and
              0 <= residual <= max(1e-13, 1e-12*initial), "Accepted ledger misses CG gate")
    if full:
        check(next(rows, None) is None, "Unexpected extra accepted ledger row")
    return accepted


PHASE_HEADER = ["step", "loads_s", "material_s", "operators_s", "rhs_s", "linear_s", "diagnostics_s"]


def inspect_phases(rows, accepted, *, full, elapsed):
    rows = iter(rows)
    check(next(rows, None) == PHASE_HEADER, "Unexpected step timing schema")
    seconds = [0.] * (len(PHASE_HEADER)-1)
    for step in range(1, accepted+1):
        row = next(rows, None)
        check(row is not None and len(row) == len(PHASE_HEADER) and int(row[0]) == step,
              "Missing or out-of-order step timing")
        values = [float(value) for value in row[1:]]
        check(all(math.isfinite(v) and v >= 0 for v in values) and sum(values) > 0,
              "Invalid step timing values")
        seconds = [previous + added for previous, added in zip(seconds, values)]
    if full:
        check(next(rows, None) is None, "Unexpected extra step timing row")
    check(math.fsum(seconds) <= elapsed, "Timed solve phases exceed recorded solver runtime")
    return dict(zip(PHASE_HEADER[1:], seconds))


CG_HEADER = ["step", "setup_s", "matvec_s", "preconditioner_s",
             "matvec_calls", "preconditioner_calls", "factor_builds"]


def inspect_cg(rows, phase_rows, accepted, *, full):
    rows, phase_rows = iter(rows), iter(phase_rows)
    check(next(rows, None) == CG_HEADER and next(phase_rows, None) == PHASE_HEADER,
          "Unexpected CG timing schema")
    total = [0.,0.,0.,0,0,0]
    for step in range(1, accepted+1):
        row, outer = next(rows, None), next(phase_rows, None)
        check(row is not None and len(row) == len(CG_HEADER) and int(row[0]) == step
              and outer is not None and len(outer) == len(PHASE_HEADER) and int(outer[0]) == step,
              "Missing or out-of-order CG timing")
        seconds = [float(x) for x in row[1:4]]
        mv, pre, factors = [int(x) for x in row[4:]]
        limit = float(outer[5])
        check(all(math.isfinite(x) and x >= 0 for x in seconds) and
              math.fsum(seconds) <= limit, "CG breakdown exceeds the linear phase")
        check(mv >= 1 and 0 <= pre <= mv and 0 <= factors <= 1, "Invalid CG kernel counts")
        total = [a+b for a,b in zip(total,[*seconds,mv,pre,factors])]
    if full:
        check(next(rows, None) is None, "Unexpected extra CG timing row")
    return dict(zip(CG_HEADER[1:],total))


MEMORY_HEADER = ["frame", "rss_kib", "virtual_kib", "peak_rss_kib", "peak_virtual_kib"]


def inspect_memory(rows, frames, *, full, cap_kib):
    rows = iter(rows)
    check(cap_kib > 0, "Invalid virtual-memory budget")
    check(next(rows, None) == MEMORY_HEADER, "Unexpected memory ledger schema")
    high_rss, high_virtual = 0, 0
    for frame in range(frames):
        row = next(rows, None)
        check(row is not None and len(row) == len(MEMORY_HEADER) and int(row[0]) == frame,
              "Missing or out-of-order memory frame")
        rss, virtual, peak_rss, peak_virtual = map(int, row[1:])
        # VmRSS is a sampled estimate; Linux getrusage and /proc RSS
        # account differently. Do not order these two physical counters.
        check(0 < rss <= virtual and 0 < peak_rss <= peak_virtual and
              virtual <= peak_virtual <= cap_kib, "Memory evidence exceeds its bounds")
        check(high_rss <= peak_rss and high_virtual <= peak_virtual, "Memory high-water mark fell")
        high_rss, high_virtual = peak_rss, peak_virtual
    if full:
        check(next(rows, None) is None, "Unexpected extra memory row")
    return high_rss, high_virtual


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("progress", type=Path)
    p.add_argument("trace", type=Path)
    p.add_argument("frame_bytes", type=int)
    p.add_argument("--manifest", type=Path)
    p.add_argument("--split", type=int)
    p.add_argument("--ledger", type=Path)
    p.add_argument("--phases", type=Path)
    p.add_argument("--cg", type=Path)
    p.add_argument("--memory", type=Path)
    p.add_argument("--cap-kib", type=int)
    p.add_argument("--steps", type=int)
    p.add_argument("--minimum", type=float)
    a = p.parse_args()
    try:
        with a.progress.open(newline="") as f:
            lines = f.readlines()
        # Read the evidence first. This avoids racing a field flushed after an
        # earlier trace stat. A trailing fragment is not evidence of a field.
        if lines and not lines[-1].endswith("\n"):
            check(a.steps is None, "Truncated final progress line")
            lines.pop()
        check((a.manifest is None) == (a.split is None), "Bounded trace requires manifest and split")
        if a.manifest is not None:
            check(a.steps is not None and 0 < a.split < a.steps and a.frame_bytes > 0,
                  "Bounded trace audit requires completed-run thresholds and a valid split")
            with a.manifest.open(newline="") as manifest, a.trace.open("rb") as suffix:
                trace_size = audit_bounded_trace(csv.reader(manifest), suffix, a.frame_bytes,
                                                 a.steps, a.split)
        else:
            trace_size = a.trace.stat().st_size
        frames, seconds, done = inspect_progress(csv.reader(lines), trace_size,
                                                 a.frame_bytes, steps=a.steps, minimum=a.minimum)
        accepted = max(0, frames-1)
        checked = None
        if a.ledger is not None:
            with a.ledger.open(newline="") as f:
                checked = inspect_ledger(csv.reader(f), accepted, full=a.steps is not None)
        if a.phases is not None:
            with a.phases.open(newline="") as f:
                timed = inspect_phases(csv.reader(f), accepted, full=a.steps is not None, elapsed=seconds)
            print("timed_phases_s=" + ",".join(f"{name}:{v:.9f}" for name,v in timed.items()))
        if a.cg is not None:
            check(a.phases is not None, "A CG ledger requires parent phase timings")
            with a.cg.open(newline="") as f, a.phases.open(newline="") as outer:
                detail = inspect_cg(csv.reader(f), csv.reader(outer), accepted, full=a.steps is not None)
            print("cg_breakdown=" + ",".join(f"{name}:{v:.9g}" for name,v in detail.items()))
        check((a.memory is None) == (a.cap_kib is None),
              "Memory audit requires its ledger and virtual budget")
        if a.memory is not None:
            with a.memory.open(newline="") as f:
                rss, virtual = inspect_memory(csv.reader(f), frames, full=a.steps is not None,
                                              cap_kib=a.cap_kib)
            print(f"accepted_frame_memory_peak_rss_kib={rss}, peak_virtual_kib={virtual}, cap_kib={a.cap_kib}")
    except (OSError, ValueError) as error:
        p.exit(1, f"{error}\n")
    print(f"independently_checked_fields={frames}, accepted_steps={max(0, frames-1)}, "
          f"solver_seconds={seconds:.9f}, returned={int(done)}" +
          (f", verified_ledger_rows={checked}" if checked is not None else ""))


if __name__ == "__main__":
    main()
