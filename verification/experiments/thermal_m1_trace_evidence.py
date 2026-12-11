#!/usr/bin/env python3
"""Keep SHA-256 for each accepted field, with raw bytes from the restart point."""
import argparse
import csv
import hashlib
from pathlib import Path
import re
import sys

HEADER = ["frame", "bytes", "sha256"]
CHUNK = 1024 * 1024


def digest_frame(source, frame_bytes, sink=None):
    digest = hashlib.sha256()
    remaining = frame_bytes
    while remaining:
        data = source.read(min(CHUNK, remaining))
        if not data:
            raise ValueError("Truncated field frame")
        digest.update(data)
        if sink is not None:
            sink.write(data)
        remaining -= len(data)
    return digest.hexdigest()


def capture(source, manifest, suffix, frame_bytes, steps, split):
    out = csv.writer(manifest, lineterminator="\n")
    out.writerow(HEADER)
    for i in range(steps + 1):
        digest = digest_frame(source, frame_bytes, suffix if i >= split else None)
        if i >= split:
            suffix.flush()
        out.writerow((i, frame_bytes, digest))
        manifest.flush()
    if source.read(1):
        raise ValueError("Extra field data after final frame")


def audit(rows, suffix, frame_bytes, steps, split):
    rows = iter(rows)
    if next(rows, None) != HEADER:
        raise ValueError("Invalid field manifest schema")
    for i in range(steps + 1):
        row = next(rows, None)
        if (row is None or len(row) != 3 or row[:2] != [str(i), str(frame_bytes)]
                or not re.fullmatch(r"[0-9a-f]{64}", row[2])):
            raise ValueError("Invalid, missing or unordered field manifest record")
        if i >= split and digest_frame(suffix, frame_bytes) != row[2]:
            raise ValueError(f"Retained field {i} does not match its digest")
    if next(rows, None) is not None or suffix.read(1):
        raise ValueError("Unexpected extra manifest record or retained field data")
    return (steps + 1) * frame_bytes


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("manifest", type=Path)
    parser.add_argument("suffix", type=Path)
    parser.add_argument("frame_bytes", type=int)
    parser.add_argument("steps", type=int)
    parser.add_argument("split", type=int)
    args = parser.parse_args()
    if args.frame_bytes < 1 or not 0 < args.split < args.steps:
        parser.error("invalid field size or checkpoint split")
    try:
        with args.manifest.open("x", newline="") as manifest, args.suffix.open("xb") as suffix:
            capture(sys.stdin.buffer, manifest, suffix, args.frame_bytes, args.steps, args.split)
    except (OSError, ValueError) as error:
        parser.exit(1, f"{error}\n")


if __name__ == "__main__":
    main()
