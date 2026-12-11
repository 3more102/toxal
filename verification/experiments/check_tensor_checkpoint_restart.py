"""Run the fixed-step restart witness in independent native processes."""
from __future__ import annotations

import re
import shutil
import time
import sys
import tempfile
from pathlib import Path

# This CTest driver also runs from a read-only source checkout.
sys.dont_write_bytecode = True

from tensor_restart_manifest import guarded_run, require_identity, run, sha256


def require(condition: bool, message: str) -> None:
    if not condition:
        raise RuntimeError(message)


def corrupt_footer(source: Path, destination: Path) -> None:
    shutil.copyfile(source, destination)
    with destination.open("r+b") as stream:
        stream.seek(-64, 2)
        begin = stream.tell()
        footer = stream.read()
        match = re.search(rb"(?m)^crc64 ([0-9a-f]{16})\r?\nend\r?\n\Z", footer)
        require(match is not None, "unexpected v2 footer")
        assert match is not None
        index = match.start(1)
        stream.seek(begin + index)
        stream.write(b"0" if footer[index : index + 1] != b"0" else b"1")


def main() -> None:
    require(2 <= len(sys.argv) <= 4, "usage: DRIVER EXECUTABLE [GRID [OTHER_RECIPE_EXECUTABLE]]")
    exe = Path(sys.argv[1]).resolve(strict=True)
    grid = int(sys.argv[2]) if len(sys.argv) >= 3 else 8
    other_recipe = Path(sys.argv[3]).resolve(strict=True) if len(sys.argv) == 4 else None
    if other_recipe is not None:
        require(other_recipe != exe, "other recipe must be a separate executable")
    with tempfile.TemporaryDirectory(prefix="tensor-v2-") as tmp:
        work = Path(tmp)
        checkpoint, corrupt = work / "native.v2", work / "corrupt.v2"
        full, replay = work / "full.bin", work / "replay.bin"
        manifest = work / "restart.json"
        ordinary = guarded_run(exe, grid, "full", checkpoint, full, manifest)
        require(ordinary.returncode == 0, ordinary.stderr.decode())
        started = time.perf_counter()
        require_identity(exe, grid, checkpoint, manifest)
        verification_time = time.perf_counter() - started
        tail = guarded_run(exe, grid, "resume", checkpoint, replay, manifest)
        require(tail.returncode == 0, tail.stderr.decode())
        corpus = ordinary.stdout.splitlines(keepends=True)
        require(len(corpus) == 6, "wrong full ledger count")
        require(tail.stdout == b"".join(corpus[3:]), "replay energy/field numeric ledger differs")
        saved_digest = corpus[2].split(b",")[1]
        require(b"initial," + saved_digest in tail.stderr.splitlines(), "restored initial field differs")
        byte_count = (grid + 1) ** 3 * 8
        require(full.stat().st_size == 6 * byte_count, "wrong full binary field count")
        require(replay.stat().st_size == 3 * byte_count, "wrong restart binary field count")
        with full.open("rb") as lhs, replay.open("rb") as rhs:
            lhs.seek(3 * byte_count)
            while chunk := rhs.read(256 * 1024):
                require(chunk == lhs.read(len(chunk)), "replay temperature array differs in bytes")
        original = sha256(checkpoint)
        fault_field = work / "fault.bin"
        corrupt_footer(checkpoint, corrupt)
        failure = run(exe, grid, "resume", corrupt, fault_field)
        require(failure.returncode == 1 and failure.stdout == b"" and not fault_field.exists(),
                "corrupt checkpoint entered the solver")
        require(b"CRC-64 mismatch" in failure.stderr, failure.stderr.decode())
        extra = work / "extra.json"
        extra.write_bytes(manifest.read_bytes() + b"{}")
        huge = work / "huge.json"
        huge.write_bytes(b" " * 513)
        changed_executable = work / exe.name
        shutil.copyfile(exe, changed_executable)
        with changed_executable.open("ab") as f:
            f.write(bytes((1,)))
        mismatch = "fixed tensor restart identity mismatch"
        controls = (
            (exe, 16 if grid == 8 else 8, "resume", checkpoint, manifest, mismatch),
            (exe, grid, "resume", corrupt, manifest, mismatch),
            (changed_executable, grid, "resume", checkpoint, manifest, mismatch),
            (exe, grid, "resume", checkpoint, extra, mismatch),
            (exe, grid, "resume", checkpoint, huge, mismatch),
            (exe, grid, "resume", checkpoint, work / "missing.json", None),
            (exe, grid, "resume", work / "missing.v2", manifest, None),
            (exe, grid, "full", checkpoint, manifest, "restart output already exists"),
        )
        if other_recipe is not None:
            controls += ((other_recipe, grid, "resume", checkpoint, manifest, mismatch),)
        saved_manifest = manifest.read_bytes()
        for program, n, mode, source, sidecar, expected in controls:
            try:
                guarded_run(program, n, mode, source, fault_field, sidecar)
            except FileNotFoundError:
                require(expected is None, "unexpected missing identity input")
            except ValueError as exc:
                require(str(exc) == expected, "unexpected identity validation error")
            else:
                raise RuntimeError("invalid manifest/configuration was accepted")
            require(not fault_field.exists(), "identity rejection wrote a field")
        try:
            guarded_run(exe, grid, "resume", checkpoint, replay, manifest)
        except ValueError as exc:
            require(str(exc) == "restart field already exists", "wrong overwrite error")
        else:
            raise RuntimeError("existing replay output could be overwritten")
        require(saved_manifest == manifest.read_bytes(), "last-good manifest changed")
        print(f"manifest_controls_rejected,{len(controls) + 1},verified_seconds,{verification_time:.6f}")
        iteration_field = work / "one_iteration.bin"
        short = run(exe, grid, "failure", checkpoint, iteration_field)
        require(short.returncode == 0 and not short.stdout and iteration_field.stat().st_size == 0,
                "an iteration-limited attempt published a field")
        require(b"forced_nonconvergence,accepted=0,initial=1" in short.stderr, short.stderr.decode())
        require(original == sha256(checkpoint),
                "the last-good checkpoint changed after a failed run")
        for line in corpus:
            print(line.decode().strip())
        for output in (ordinary, tail, short):
            print(output.stderr.decode().strip())
        print(f"replayed_bytes,{replay.stat().st_size}")
        print(f"checkpoint_bytes,{checkpoint.stat().st_size},sha256,{original}")
        print("crc_rejected,one_iteration_rejected,last_good_unchanged")


if __name__ == "__main__":
    main()
