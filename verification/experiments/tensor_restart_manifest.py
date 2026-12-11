"""Run the fixed tensor experiment with a versioned restart identity sidecar.

This is an experiment runner for trusted, exclusive directories, not a signed
checkpoint format or a replacement for native v2 checks.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import subprocess
import sys
from pathlib import Path


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(256 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def identity(exe: Path, grid: int, checkpoint: Path) -> bytes:
    # The full and resume modes instantiate the same fixed recipe from this
    # executable. Grid is the only externally supplied physical parameter.
    return (json.dumps({
        "protocol": "toxal.fixed-tensor-restart/1",
        "grid": grid,
        "executable_sha256": sha256(exe),
        "checkpoint_sha256": sha256(checkpoint),
    }, sort_keys=True, separators=(",", ":")) + "\n").encode("ascii")


def require_identity(exe: Path, grid: int, checkpoint: Path, manifest: Path) -> None:
    # Compare exact canonical bytes. Invalid JSON, duplicates, unexpected fields
    # and unreasonably large files are rejected without parsing or allocation.
    with manifest.open("rb") as stream:
        saved = stream.read(513)
    if len(saved) > 512 or saved != identity(exe, grid, checkpoint):
        raise ValueError("fixed tensor restart identity mismatch")


def run(exe: Path, grid: int, mode: str, checkpoint: Path, field: Path):
    return subprocess.run(
        [str(exe), str(grid), mode, str(checkpoint), str(field)],
        capture_output=True,
        check=False,
        timeout=120,
    )


def guarded_run(exe: Path, grid: int, mode: str, checkpoint: Path, field: Path,
                manifest: Path):
    paths = [item.resolve() for item in (exe, checkpoint, field, manifest)]
    if len(set(paths)) != len(paths):
        raise ValueError("restart paths must be distinct")
    if mode == "resume":
        if os.path.lexists(field):
            raise ValueError("restart field already exists")
        require_identity(exe, grid, checkpoint, manifest)
    elif mode == "full":
        if any(os.path.lexists(path) for path in (checkpoint, field, manifest)):
            raise ValueError("restart output already exists")
    else:
        raise ValueError("invalid guarded restart mode")
    result = run(exe, grid, mode, checkpoint, field)
    if mode == "full" and result.returncode == 0:
        # Readers cannot use partial sidecars: canonical equality rejects them.
        # Preserve a previous manifest rather than overwriting it.
        with manifest.open("xb") as stream:
            stream.write(identity(exe, grid, checkpoint))
    return result


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("executable", type=Path)
    parser.add_argument("grid", type=int, choices=(8, 16, 32, 48))
    parser.add_argument("mode", choices=("full", "resume"))
    parser.add_argument("checkpoint", type=Path)
    parser.add_argument("field", type=Path)
    parser.add_argument("manifest", type=Path)
    args = parser.parse_args()
    try:
        result = guarded_run(args.executable.resolve(strict=True), args.grid, args.mode,
                             args.checkpoint, args.field, args.manifest)
    except (OSError, ValueError, subprocess.TimeoutExpired) as exc:
        print(exc, file=sys.stderr)
        return 1
    sys.stdout.buffer.write(result.stdout)
    sys.stderr.buffer.write(result.stderr)
    return result.returncode


if __name__ == "__main__":
    raise SystemExit(main())
