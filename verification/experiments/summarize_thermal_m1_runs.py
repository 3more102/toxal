#!/usr/bin/env python3
"""Summarize supervised endurance attempts without counting partial prefixes.

Only explicitly supplied, independently identified active directories are
labelled active. A directory still writing should be inspected again later.
"""
import argparse
import csv
from datetime import datetime, timezone
import json
from pathlib import Path
import re
import sys

from check_thermal_m1_progress import HEADER, inspect_ledger, inspect_memory, inspect_progress
from thermal_m1_trace_evidence import HEADER as FRAME_HEADER

PROFILES = {"frontier": 129 * 129 * 209 * 8, "wide": 65 * 65 * 33 * 8}
GATES = {"full": (3600, "M1_VERIFICATION_PASS"), "half-hour": (1800, "HALF_HOUR_VERIFICATION_PASS")}
COMPLETION = {marker for _, marker in GATES.values()}


def complete_lines(path):
    """Ignore an in-flight, non-newline-terminated trailing row."""
    if not path.exists():
        return []
    return [line for line in path.read_text().splitlines(keepends=True) if line.endswith("\n")]


def read_frame_count(folder, profile, trace_mode):
    size = PROFILES[profile]
    if trace_mode == "all":
        path = folder / "full.trace"
        return path.stat().st_size // size if path.exists() else 0
    if trace_mode != "bounded":
        raise ValueError("Unknown trace mode")
    rows = iter(csv.reader(complete_lines(folder / "full.frames.csv")))
    header = next(rows, None)
    if header is None:
        return 0
    if header != FRAME_HEADER:
        raise ValueError("Unexpected field manifest header")
    count = 0
    for row in rows:
        if (row[:2] != [str(count), str(size)] or len(row) != 3
                or not re.fullmatch(r"[0-9a-f]{64}", row[2])):
            raise ValueError("Malformed or unordered field manifest")
        count += 1
    return count


def summarize(folder, active):
    status = [line.strip() for line in complete_lines(folder / "status.txt")]
    keys = {}
    for line in status:
        if "=" not in line or line.startswith("phase="):
            continue
        key, value = line.split("=", 1)
        if key in keys:
            raise ValueError(f"Duplicate status key: {key}")
        keys[key] = value
    planned = int(keys["steps"])
    started = datetime.fromisoformat(keys["started"].replace("Z", "+00:00"))
    if started.utcoffset() is None:
        raise ValueError("Run start requires a timezone")
    profile, mode = keys["profile"], keys["mode"]
    is_active = folder.resolve() in active
    result = dict(directory=folder.name, mode=mode, profile=profile,
                  planned_steps=planned, started=started.astimezone(timezone.utc).isoformat(), cap_mib=int(keys["cap_mib"]),
                  state="active" if is_active else "interrupted",
                  fields=0, accepted_steps=0, solver_seconds=0., returned=False)
    if "PREFLIGHT_OK_ONLY" in status:
        phases = [line.split(",", 1)[0] for line in status if line.startswith("phase=")]
        if (status.count("PREFLIGHT_OK_ONLY") != 1
                or phases != ["phase=preflight", "phase=preflight_only"]
                or is_active or "failed_phase" in keys
                or not keys.get("finished")
                or not 0 < int(keys["required_disk_mib"]) <= int(keys["available_disk_mib"])
                or any((folder / name).exists() for name in
                       ("solve", "full.progress", "full.trace", "full.frames.csv", "state.chk",
                        "full.suffix", "full.ledger", "resume.trace"))
                or COMPLETION.intersection(status)):
            raise ValueError("Invalid preflight-only evidence")
        result["state"] = "preflight_only"
        return result
    progress = list(csv.reader(complete_lines(folder / "full.progress")))
    manifest_frames = read_frame_count(folder, profile, keys.get("trace_mode", "all"))
    if progress:
        if progress[0] != HEADER:
            raise ValueError("Unexpected progress schema")
        # An async manifest can be behind the progress writer while it flushes.
        # Aged evidence can be presented as a prefix, never as completion.
        prefix = [progress[0]]
        n = 0
        for row in progress[1:]:
            if n > manifest_frames or (row and row[0] == "field" and n == manifest_frames):
                break
            prefix.append(row)
            if row and row[0] == "field":
                n += 1
        size = PROFILES[profile]
        frames, seconds, returned = inspect_progress(iter(prefix), manifest_frames * size, size)
        if frames:
            ledger = csv.reader(complete_lines(folder / "full.ledger"))
            memory = csv.reader(complete_lines(folder / "full.memory"))
            accepted = max(0, frames - 1)
            inspect_ledger(ledger, accepted, full=False)
            rss, va = inspect_memory(memory, frames, full=False, cap_kib=result["cap_mib"] * 1024)
            result.update(fields=frames, accepted_steps=accepted, solver_seconds=seconds,
                          returned=returned, peak_rss_kib=rss, peak_virtual_kib=va)
    if any(line.startswith("failed_phase=") for line in status):
        result["state"] = "failed"
    matching = COMPLETION.intersection(status)
    if matching:
        if mode not in GATES:
            raise ValueError("Non-endurance mode contains endurance marker")
        if profile != "frontier":
            raise ValueError("Endurance completion requires the frontier mesh profile")
        minimum, marker = GATES[mode]
        if (matching != {marker} or status.count(marker) != 1 or not any(x.startswith("phase=complete,") for x in status)
                or "failed_phase" in keys or keys.get("minimum_solver_seconds", str(minimum)) != str(minimum)
                or not result["returned"] or result["accepted_steps"] != planned or planned < 12
                or manifest_frames != planned + 1 or result["solver_seconds"] < minimum):
            raise ValueError("Invalid endurance completion claim")
        size = PROFILES[profile]
        if keys.get("trace_mode", "all") == "all" and (folder / "full.trace").stat().st_size != (planned + 1) * size:
            raise ValueError("Unexpected extra raw field bytes")
        inspect_progress(iter(prefix), manifest_frames * size, size, steps=planned, minimum=minimum)
        inspect_ledger(csv.reader(complete_lines(folder / "full.ledger")), planned, full=True)
        inspect_memory(csv.reader(complete_lines(folder / "full.memory")), planned + 1,
                       full=True, cap_kib=result["cap_mib"] * 1024)
        result["state"] = "pass"
    elif mode not in GATES and any(x.startswith("phase=complete,") for x in status):
        result["state"] = "diagnostic_only"
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directories", nargs="+", type=Path)
    parser.add_argument("--active", type=Path, action="append", default=[])
    args = parser.parse_args()
    paths = [p.resolve() for p in args.directories]
    if len(paths) != len(set(paths)):
        parser.error("Repeated run directory")
    active = {p.resolve() for p in args.active}
    if not active.issubset(paths):
        parser.error("Active path not requested")
    runs, seen = [], set()
    failed = False
    for p in paths:
        try:
            run = summarize(p, active)
            fingerprint = (run["mode"], run["profile"], run["started"])
            if fingerprint in seen:
                raise ValueError("Same run start appears in a second directory")
            seen.add(fingerprint)
            runs.append(run)
        except (ValueError, OSError, KeyError) as error:
            failed = True
            runs.append(dict(directory=p.name, state="invalid_evidence", error=str(error)))
    summary = {mode: sum(r.get("mode") == mode and r["state"] == "pass" for r in runs) for mode in GATES}
    print(json.dumps(dict(passed=summary, runs=runs), indent=2))
    return int(failed)


if __name__ == "__main__":
    sys.exit(main())
