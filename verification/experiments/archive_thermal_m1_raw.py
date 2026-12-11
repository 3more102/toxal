#!/usr/bin/env python3
"""Losslessly archive proven scratch files from a completed bounded run."""
import argparse
import hashlib
from pathlib import Path
import shutil
import subprocess
import sys

from summarize_thermal_m1_runs import summarize

ARTIFACTS = ("state.chk", "full.suffix", "resume.trace", "cap.trace")
CHUNK = 1024 ** 2


def ensure_verified(proof, raw, archive):
    run = summarize(proof, set())
    if run["state"] != "pass" or not (proof / "final-artifacts.sha256").is_file():
        raise ValueError("Need a completed endurance run and final artifact checksums")
    # Verify actual directory identity, never operate on an arbitrary caller path.
    location = (proof / "raw-location.txt").read_text().splitlines()
    if location != [f"raw_directory={raw}"]:
        raise ValueError("Raw directory does not match the launcher record or is archived")
    if archive.is_relative_to(raw) or archive.exists() or archive.is_symlink():
        raise ValueError("Archive must be new and outside raw scratch")
    if any(not (raw/n).is_file() or (raw/n).is_symlink() or not (raw/n).stat().st_size
           for n in ARTIFACTS):
        raise ValueError("Missing or unexpected raw artifact")
    needed = sum((raw/n).stat().st_size for n in ARTIFACTS) + 16*CHUNK
    if shutil.disk_usage(archive.parent).free < needed:
        raise ValueError("Archive destination cannot fit the conservative byte budget")


def file_hash(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def pipe(first, second, output=None):
    with subprocess.Popen(first, stdout=subprocess.PIPE) as source:
        try:
            sink = subprocess.run(second, stdin=source.stdout, stdout=output)
        finally:
            source.stdout.close()
        if sink.returncode or source.wait():
            raise ValueError("Lossless archive write or comparison failed")


def archive_run(proof, raw, archive, *, release=False):
    proof, raw = proof.resolve(strict=True), raw.resolve(strict=True)
    archive = archive.parent.resolve(strict=True) / archive.name
    ensure_verified(proof, raw, archive)
    prior = {n: file_hash(raw/n) for n in ARTIFACTS}
    final = dict((column[1], column[0]) for line in (proof/"final-artifacts.sha256").read_text().splitlines()
                 if len(column := line.split(maxsplit=1)) == 2)
    if any(final.get(n) != prior[n] for n in ("state.chk", "full.suffix", "resume.trace", "cap.trace")):
        raise ValueError("Raw integrity disagrees with launcher completion")
    stage = archive.with_name(archive.name + ".staging")
    try:
        with stage.open("xb") as out:
            pipe(["tar", "-cf", "-", "-C", str(raw), "--", *ARTIFACTS],
                 ["zstd", "-q", "-1", "-T1"], output=out)
        pipe(["zstd", "-q", "-dc", str(stage)], ["tar", "-df", "-", "-C", str(raw)])
        # Link prevents an overwrite if the requested output was created in flight.
        archive.hardlink_to(stage)
    except BaseException:
        # Only remove a file this invocation created, not an older attempt.
        if "out" in locals():
            stage.unlink(missing_ok=True)
        raise
    stage.unlink()
    (proof/"local-raw-artifacts.sha256").write_text("".join(f"{v}  {n}\n" for n,v in prior.items()))
    (proof/"local-raw-archive.sha256").write_text(f"{file_hash(archive)}  {archive}\n")
    with (proof/"raw-location.txt").open("a") as loc:
        loc.write(f"lossless_archive={archive}\nverification=tar-byte-compare\n")
    if release:
        # Digest recheck just before removing only these known generated files.
        if any(file_hash(raw/n) != prior[n] for n in ARTIFACTS):
            raise ValueError("Raw artifact changed after archive validation; no release")
        for n in ARTIFACTS:
            (raw/n).unlink()


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("proof", type=Path)
    p.add_argument("raw", type=Path)
    p.add_argument("archive", type=Path)
    p.add_argument("--release", action="store_true",
                   help="only after a verified archive, remove the exact archived raw files")
    a = p.parse_args()
    try:
        archive_run(a.proof, a.raw, a.archive, release=a.release)
    except (OSError, ValueError) as err:
        p.exit(1, f"{err}\n")
    print(a.archive)


if __name__ == "__main__":
    sys.exit(main())
