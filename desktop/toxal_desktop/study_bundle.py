"""Archive, verify, and optionally replay an accepted stationary box study."""

import argparse
import hashlib
import json
import os
from pathlib import Path
import re
import subprocess
import tempfile
from zipfile import BadZipFile, ZIP_DEFLATED, ZIP_STORED, ZipFile, ZipInfo
from zlib import error as CompressionError


_FORMAT = "toxal.study-bundle"
_RESULT_PROTOCOL = "TOXAL_RESULT 1"
_MANIFEST = "manifest.json"
_MANIFEST_LIMIT = 4096
_RUNNER_LIMIT = 512 * 1024**2
_ENTRY_LIMITS = {"project.toxal": 65536, "solution.vtk": 128 * 1024**2, "solver-result.txt": 4096}


def _digest(source, limit, output=None):
    digest = hashlib.sha256()
    size = 0
    while chunk := source.read(65536):
        size += len(chunk)
        if size > limit:
            raise ValueError("Study entry exceeds its allowed size.")
        digest.update(chunk)
        if output is not None:
            output.write(chunk)
    return {"bytes": size, "sha256": digest.hexdigest()}


def _digest_bytes(payload):
    return {"bytes": len(payload), "sha256": hashlib.sha256(payload).hexdigest()}


def solver_fingerprint(path):
    """Identify local executable bytes, not its runtime dependencies or trust."""
    if not path.is_file():
        raise ValueError("Expected a regular solver executable.")
    with path.open("rb") as source:
        return _digest(source, _RUNNER_LIMIT)["sha256"]


def _sha256_string(value):
    return isinstance(value, str) and re.fullmatch(r"[0-9a-f]{64}", value) is not None


def write_study_bundle(destination, project, field, summary, *, expected, runner_sha256=None):
    manifest = {
        "format": _FORMAT,
        "version": 1,
        "result_protocol": _RESULT_PROTOCOL,
        "entries": {},
    }
    if runner_sha256 is not None:
        if not _sha256_string(runner_sha256):
            raise ValueError("Invalid study solver fingerprint.")
        manifest["version"] = 2
        manifest["runner_sha256"] = runner_sha256
    with ZipFile(destination, "x", compression=ZIP_DEFLATED) as archive:
        for name, path in (("project.toxal", project), ("solution.vtk", field)):
            info = ZipInfo(name)
            info.compress_type = ZIP_DEFLATED
            with path.open("rb") as source, archive.open(info, "w") as output:
                try:
                    actual = _digest(source, expected[name]["bytes"], output)
                except ValueError as error:
                    raise ValueError(f"{name} differs from the accepted study.") from error
            if actual != expected[name]:
                raise ValueError(f"{name} differs from the accepted study.")
            manifest["entries"][name] = actual
        archive.writestr(ZipInfo("solver-result.txt"), summary)
        manifest["entries"]["solver-result.txt"] = _digest_bytes(summary)
        archive.writestr(ZipInfo(_MANIFEST), json.dumps(manifest, indent=2, sort_keys=True) + "\n")


def _unique_keys(pairs):
    result = {}
    for key, value in pairs:
        if key in result:
            raise ValueError(f"Duplicate field in study manifest: {key!r}.")
        result[key] = value
    return result


def _verified_entries(bundle, *, stage=None):
    if not bundle.is_file():
        raise ValueError("Expected a study ZIP file.")
    if bundle.stat().st_size > sum(_ENTRY_LIMITS.values()) + 1024**2:
        raise ValueError("Study ZIP is too large.")
    with ZipFile(bundle) as archive:
        names = archive.namelist()
        if len(names) != len(_ENTRY_LIMITS) + 1 or set(names) != {*_ENTRY_LIMITS, _MANIFEST}:
            raise ValueError("Unexpected, missing or duplicate study archive entries.")
        for info in archive.infolist():
            limit = _MANIFEST_LIMIT if info.filename == _MANIFEST else _ENTRY_LIMITS[info.filename]
            if not 0 < info.file_size <= limit or info.compress_type not in (ZIP_STORED, ZIP_DEFLATED):
                raise ValueError(f"Unsupported size or compression for {info.filename}.")
        with archive.open(_MANIFEST) as source:
            manifest = json.loads(source.read(_MANIFEST_LIMIT + 1).decode("utf-8"),
                                  object_pairs_hook=_unique_keys)
        if not isinstance(manifest, dict) or type(manifest.get("version")) is not int:
            raise ValueError("Unsupported or incomplete box-study manifest.")
        version = manifest["version"]
        keys = {"format", "version", "result_protocol", "entries"}
        runner_sha256 = None
        if version == 2:
            keys.add("runner_sha256")
            runner_sha256 = manifest.get("runner_sha256")
            if not _sha256_string(runner_sha256):
                raise ValueError("Invalid study solver fingerprint.")
        if (version not in (1, 2) or set(manifest) != keys
                or manifest["format"] != _FORMAT or manifest["result_protocol"] != _RESULT_PROTOCOL
                or not isinstance(manifest["entries"], dict) or set(manifest["entries"]) != set(_ENTRY_LIMITS)):
            raise ValueError("Unsupported or incomplete box-study manifest.")
        entries = manifest["entries"]
        for name, entry in entries.items():
            if (not isinstance(entry, dict) or set(entry) != {"bytes", "sha256"}
                    or type(entry["bytes"]) is not int or entry["bytes"] != archive.getinfo(name).file_size
                    or not _sha256_string(entry["sha256"])):
                raise ValueError(f"Invalid manifest entry for {name}.")
            with archive.open(name) as source:
                if stage is not None and name == stage[0]:
                    # The caller selects a fixed member and destination.
                    # Never let the archive choose a path or program.
                    with stage[1].open("xb") as destination:
                        actual = _digest(source, entry["bytes"], destination)
                else:
                    actual = _digest(source, entry["bytes"])
            if actual != entry:
                raise ValueError(f"Archived {name} has a digest mismatch.")
        return entries, runner_sha256


def verify(bundle):
    """Verify the archive's declared integrity, not provenance or physics."""
    entries, _ = _verified_entries(Path(bundle))
    return entries["solution.vtk"]["sha256"]


def _restore_member(bundle, destination, member):
    destination = Path(destination)
    suffix = Path(member).suffix
    if destination.suffix.lower() != suffix:
        raise ValueError(f"Restore destination requires a {suffix} extension.")
    with tempfile.TemporaryDirectory(prefix=".toxal-restore-", dir=destination.parent) as directory:
        staged = Path(directory) / member
        entries, _ = _verified_entries(Path(bundle), stage=(member, staged))
        try:
            # Staging on the same filesystem makes publication atomic. A link
            # never replaces an existing entry, including a concurrent creator.
            os.link(staged, destination)
        except FileExistsError as error:
            raise ValueError("Restore destination already exists; choose a new file.") from error
        return entries["solution.vtk"]["sha256"]


def restore_project(bundle, destination):
    """Verify the whole ZIP, then publish its saved input without overwriting."""
    return _restore_member(bundle, destination, "project.toxal")


def restore_vtk(bundle, destination):
    """Verify the whole ZIP, then publish its archived field without solving."""
    return _restore_member(bundle, destination, "solution.vtk")


def replay(bundle, runner, *, require_same_runner=False):
    """Use an explicitly supplied trusted runner and require exact output."""
    executable = Path(runner).resolve(strict=True)
    with tempfile.TemporaryDirectory(prefix="toxal-box-replay-") as directory:
        work = Path(directory)
        project = work / "project.toxal"
        result = work / "replayed.vtk"
        entries, archived_solver = _verified_entries(Path(bundle), stage=("project.toxal", project))
        hint = ""
        if require_same_runner and archived_solver is None:
            raise ValueError("Study has no archived solver fingerprint; strict replay cannot verify it.")
        if archived_solver is not None and solver_fingerprint(executable) != archived_solver:
            if require_same_runner:
                raise ValueError("Selected solver fingerprint differs from the archived solver SHA-256 "
                                 + archived_solver + ". Solver not run.")
            hint = (" Replay used a different binary from the archived solver; "
                    "try the original build identified by SHA-256 " + archived_solver + ".")
        run = subprocess.run([str(executable), "solve", str(project), "--vtk", str(result)],
                             cwd=work, capture_output=True, timeout=120, check=False)
        if require_same_runner and solver_fingerprint(executable) != archived_solver:
            raise ValueError("Solver fingerprint changed during replay.")
        if run.returncode:
            raise ValueError("Replay solver failed: " + run.stderr[:1024].decode("utf-8", "replace").rstrip() + hint)
        if _digest_bytes(run.stdout) != entries["solver-result.txt"]:
            raise ValueError("Solver summary differs from the archived study." + hint)
        if not result.is_file():
            raise ValueError("Replay solver did not produce a VTK file." + hint)
        with result.open("rb") as source:
            if _digest(source, _ENTRY_LIMITS["solution.vtk"]) != entries["solution.vtk"]:
                raise ValueError("Replayed VTK differs from the archived study." + hint)
        return entries["solution.vtk"]["sha256"]


def main():
    parser = argparse.ArgumentParser(description="Verify an exported stationary box-study ZIP.")
    parser.add_argument("bundle", type=Path, help="Desktop study ZIP; no manual extraction required")
    operation = parser.add_mutually_exclusive_group()
    operation.add_argument("--runner", type=Path, help="Run exact replay using a trusted installed toxal-run")
    operation.add_argument("--restore-project", type=Path, metavar="NEW.toxal",
                           help="Verify the ZIP and save its input to a new project file without running the solver")
    operation.add_argument("--restore-vtk", type=Path, metavar="NEW.vtk",
                           help="Verify the ZIP and save its archived VTK field without running the solver")
    parser.add_argument("--require-same-runner", action="store_true",
                        help="Require the recorded solver SHA-256 before and after exact replay")
    parser.add_argument("--json", action="store_true", help="Print a versioned result for CI scripts")
    args = parser.parse_args()
    if args.require_same_runner and args.runner is None:
        parser.error("--require-same-runner requires --runner")
    mode = ("restore_project" if args.restore_project is not None else
            "restore_vtk" if args.restore_vtk is not None else
            "exact_replay" if args.runner is not None else "integrity")
    report = {"schema_version": 1, "mode": mode}
    try:
        if args.restore_project is not None:
            digest = restore_project(args.bundle, args.restore_project)
            message = "Archive verified; project restored. Solver not run."
        elif args.restore_vtk is not None:
            digest = restore_vtk(args.bundle, args.restore_vtk)
            message = "Archive verified; VTK restored. Solver not run."
        elif args.runner is None:
            digest = verify(args.bundle)
            message = "Archive hashes and sizes match; solver not run."
        else:
            digest = replay(args.bundle, args.runner, require_same_runner=args.require_same_runner)
            message = "Exact replay: solver summary and VTK match."
            if args.require_same_runner:
                report["runner_fingerprint_verified"] = True
                message += " Recorded solver fingerprint matched before and after replay."
    except (BadZipFile, CompressionError, OSError, RuntimeError, ValueError, subprocess.TimeoutExpired) as error:
        if args.json:
            print(json.dumps({**report, "ok": False, "error": str(error)}, sort_keys=True))
            return 1
        parser.exit(1, f"Study verification refused: {error}\n")
    if args.json:
        print(json.dumps({**report, "ok": True, "vtk_sha256": digest}, sort_keys=True))
    else:
        print(f"{message} VTK SHA-256 {digest}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
