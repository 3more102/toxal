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


def write_study_bundle(destination, project, field, summary, *, expected):
    manifest = {
        "format": _FORMAT,
        "version": 1,
        "result_protocol": _RESULT_PROTOCOL,
        "entries": {},
    }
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


def _verified_entries(bundle, project=None):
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
        if (not isinstance(manifest, dict) or set(manifest) != {"format", "version", "result_protocol", "entries"}
                or manifest["format"] != _FORMAT or type(manifest["version"]) is not int
                or manifest["version"] != 1 or manifest["result_protocol"] != _RESULT_PROTOCOL
                or not isinstance(manifest["entries"], dict) or set(manifest["entries"]) != set(_ENTRY_LIMITS)):
            raise ValueError("Unsupported or incomplete box-study manifest.")
        entries = manifest["entries"]
        for name, entry in entries.items():
            if (not isinstance(entry, dict) or set(entry) != {"bytes", "sha256"}
                    or type(entry["bytes"]) is not int or entry["bytes"] != archive.getinfo(name).file_size
                    or not isinstance(entry["sha256"], str) or not re.fullmatch(r"[0-9a-f]{64}", entry["sha256"])):
                raise ValueError(f"Invalid manifest entry for {name}.")
            with archive.open(name) as source:
                if name == "project.toxal" and project is not None:
                    # Only this fixed filename is staged. Never extract names
                    # from the archive or allow it to select a program/flags.
                    with project.open("xb") as destination:
                        actual = _digest(source, entry["bytes"], destination)
                else:
                    actual = _digest(source, entry["bytes"])
            if actual != entry:
                raise ValueError(f"Archived {name} has a digest mismatch.")
        return entries


def verify(bundle):
    """Verify the archive's declared integrity, not provenance or physics."""
    return _verified_entries(Path(bundle))["solution.vtk"]["sha256"]


def restore_project(bundle, destination):
    """Verify the whole ZIP, then publish its saved input without overwriting."""
    destination = Path(destination)
    if destination.suffix.lower() != ".toxal":
        raise ValueError("Restore destination requires a .toxal extension.")
    with tempfile.TemporaryDirectory(prefix=".toxal-restore-", dir=destination.parent) as directory:
        staged = Path(directory) / "project.toxal"
        entries = _verified_entries(Path(bundle), staged)
        try:
            # Staging on the same filesystem makes publication atomic. A link
            # never replaces an existing entry, including a concurrent creator.
            os.link(staged, destination)
        except FileExistsError as error:
            raise ValueError("Restore destination already exists; choose a new file.") from error
        return entries["solution.vtk"]["sha256"]


def replay(bundle, runner):
    """Use an explicitly supplied trusted runner and require exact output."""
    executable = Path(runner).resolve(strict=True)
    with tempfile.TemporaryDirectory(prefix="toxal-box-replay-") as directory:
        work = Path(directory)
        project = work / "project.toxal"
        result = work / "replayed.vtk"
        entries = _verified_entries(Path(bundle), project)
        run = subprocess.run([str(executable), "solve", str(project), "--vtk", str(result)],
                             cwd=work, capture_output=True, timeout=120, check=False)
        if run.returncode:
            raise ValueError("Replay solver failed: " + run.stderr[:1024].decode("utf-8", "replace"))
        if _digest_bytes(run.stdout) != entries["solver-result.txt"]:
            raise ValueError("Solver summary differs from the archived study.")
        if not result.is_file():
            raise ValueError("Replay solver did not produce a VTK file.")
        with result.open("rb") as source:
            if _digest(source, _ENTRY_LIMITS["solution.vtk"]) != entries["solution.vtk"]:
                raise ValueError("Replayed VTK differs from the archived study.")
        return entries["solution.vtk"]["sha256"]


def main():
    parser = argparse.ArgumentParser(description="Verify an exported stationary box-study ZIP.")
    parser.add_argument("bundle", type=Path, help="Desktop study ZIP; no manual extraction required")
    operation = parser.add_mutually_exclusive_group()
    operation.add_argument("--runner", type=Path, help="Run exact replay using a trusted installed toxal-run")
    operation.add_argument("--restore-project", type=Path, metavar="NEW.toxal",
                           help="Verify the ZIP and save its input to a new project file without running the solver")
    parser.add_argument("--json", action="store_true", help="Print a versioned result for CI scripts")
    args = parser.parse_args()
    mode = "restore_project" if args.restore_project is not None else "exact_replay" if args.runner else "integrity"
    report = {"schema_version": 1, "mode": mode}
    try:
        if args.restore_project is not None:
            digest = restore_project(args.bundle, args.restore_project)
            message = "Archive verified; project restored. Solver not run."
        elif args.runner is None:
            digest = verify(args.bundle)
            message = "Archive hashes and sizes match; solver not run."
        else:
            digest = replay(args.bundle, args.runner)
            message = "Exact replay: solver summary and VTK match."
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
