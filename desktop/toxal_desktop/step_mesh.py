"""Convert a bounded single-solid STEP file via a separately installed Gmsh."""

import argparse
from dataclasses import dataclass
import math
import os
from pathlib import Path
import shutil
import subprocess
import tempfile
import time

from .mesh_inspection import MeshInspection, _reals, _uint


_LIMIT = 16 * 1024 * 1024
_TETRAHEDRA_LIMIT = 196_608
_GEO = """SetFactory("OpenCASCADE");
Geometry.OCCTargetUnit = "M";
Geometry.OCCImportLabels = 0;
v() = ShapeFromFile("input.step");
If (#v() != 1)
  Error("Expected exactly one STEP solid");
  Exit;
EndIf
bb() = BoundingBox Volume{v(0)};
span = Max(bb(3)-bb(0), Max(bb(4)-bb(1), bb(5)-bb(2)));
If (span <= 0 || span / mesh_size > 96)
  Error("Requested mesh spacing is too fine for this STEP size");
  Exit;
EndIf
s() = Boundary{ Volume{v(0)}; };
If (#s() < 2 || #s() > 512)
  Error("STEP solid must have between 2 and 512 boundary surfaces");
  Exit;
EndIf
Printf("TOXAL_STEP_BOUNDS 1") > "bounds.txt";
For i In {0:#s()-1}
  t = Abs(s(i));
  Physical Surface(Sprintf("STEP surface %g", t), t) = {t};
  face() = BoundingBox Surface{t};
  Printf("%g %.17g %.17g %.17g %.17g %.17g %.17g", t,
         face(0), face(1), face(2), face(3), face(4), face(5)) >> "bounds.txt";
EndFor
Physical Volume("STEP solid", 1) = {v(0)};
Mesh.MeshSizeMin = mesh_size;
Mesh.MeshSizeMax = mesh_size;
Mesh.ElementOrder = 1;
Mesh.Binary = 0;
Mesh.MshFileVersion = 2.2;
"""


@dataclass(frozen=True)
class StepConversion:
    inspection: MeshInspection
    surface_bounds: tuple[tuple[int, tuple[float, ...]], ...]

    def describe_bounds(self):
        def axes(bounds):
            return ", ".join(f"{axis} [{lo:.6g}, {hi:.6g}]" for axis, lo, hi in
                             zip("XYZ", bounds[:3], bounds[3:]))

        return {tag: f"{axes(bounds)} m" for tag, bounds in self.surface_bounds}


def _read_surface_bounds(path, surfaces):
    with path.open("rb") as stream:
        data = stream.read(65537)
    if len(data) > 65536:
        raise ValueError("STEP surface bounds report exceeds its size limit.")
    rows = data.decode("ascii").splitlines()
    if not rows or rows[0] != "TOXAL_STEP_BOUNDS 1" or len(rows) != len(surfaces) + 1:
        raise ValueError("Incomplete STEP surface bounds report.")
    expected = {group.tag for group in surfaces}
    seen = {}
    for row in rows[1:]:
        word, _, coordinates = row.partition(" ")
        tag = _uint(word)
        bounds = _reals(coordinates, 6)
        if (tag not in expected or tag in seen or
                any(lo > hi for lo, hi in zip(bounds[:3], bounds[3:]))):
            raise ValueError("STEP surface bounds disagree with the validated mesh tags.")
        seen[tag] = bounds
    return tuple(sorted(seen.items()))


class StepConversionCancelled(ValueError):
    """The active converter was stopped before publishing output."""


def _check_cancel(cancel):
    if cancel is not None and cancel.is_set():
        raise StepConversionCancelled("STEP conversion cancelled.")


def _launch(executable, args, cwd, timeout, cancel=None):
    _check_cancel(cancel)
    command = [str(executable.resolve(strict=True)), *map(str, args)]
    options = dict(cwd=cwd, stdin=subprocess.DEVNULL,
                   creationflags=getattr(subprocess, "CREATE_NO_WINDOW", 0))
    if cancel is None:
        return subprocess.run(command, capture_output=True, timeout=timeout, check=False, **options)
    deadline = time.monotonic() + timeout
    with subprocess.Popen(command, stdout=subprocess.PIPE, stderr=subprocess.PIPE, **options) as process:
        try:
            while True:
                _check_cancel(cancel)
                remaining = deadline - time.monotonic()
                if remaining <= 0:
                    raise subprocess.TimeoutExpired(command, timeout)
                try:
                    stdout, stderr = process.communicate(timeout=min(remaining, 0.2))
                    break
                except subprocess.TimeoutExpired:
                    pass
        except BaseException:
            process.kill()
            process.communicate()
            raise
        _check_cancel(cancel)
        return subprocess.CompletedProcess(command, process.returncode, stdout, stderr)


def mesh_step(source, destination, size_m, gmsh, runner, *, cancel=None):
    """Return native mesh inspection and matching CAD bounds; do not publish on failure."""
    _check_cancel(cancel)
    if (not math.isfinite(size_m) or size_m <= 0 or
            source.suffix.lower() not in {".step", ".stp"} or not source.is_file()):
        raise ValueError("Choose a regular STEP file and a positive finite mesh spacing in metres.")
    if (destination.suffix.lower() != ".msh" or destination.is_symlink() or
            (destination.exists() and (not destination.is_file() or destination.samefile(source)))):
        raise ValueError("Choose a separate regular .msh destination.")
    with source.open("rb") as stream:
        step = stream.read(_LIMIT + 1)
    if (len(step) > _LIMIT or not step.startswith(b"ISO-10303-21;")
            or not step.rstrip().endswith(b"END-ISO-10303-21;")):
        raise ValueError("Expected a complete ISO 10303-21 STEP file of at most 16 MiB.")

    with tempfile.TemporaryDirectory(prefix=".toxal-step-", dir=destination.parent) as directory:
        work = Path(directory)
        (work / "input.step").write_bytes(step)
        (work / "convert.geo").write_text(_GEO, encoding="ascii")
        generated = work / "converted.msh"
        result = _launch(gmsh, ["convert.geo", "-setnumber", "mesh_size", repr(size_m),
                                "-3", "-o", generated.name, "-format", "msh2",
                                "-v", "2", "-nopopup", "-nt", "1"], work, 60, cancel)
        if result.returncode or result.stderr.strip() or not generated.is_file():
            message = (result.stderr or result.stdout)[:1024].decode("utf-8", "replace").strip()
            raise ValueError(message or "Gmsh failed to create a volume mesh.")
        if generated.stat().st_size > _LIMIT:
            raise ValueError("Gmsh output exceeded the 16 MiB native solver limit.")
        inspection = _launch(runner, ["inspect-mesh", generated.resolve()], work, 15, cancel)
        if inspection.returncode:
            diagnostic = inspection.stderr[:1024].decode("utf-8", "replace").strip()
            raise ValueError(diagnostic or "Toxal rejected the generated mesh.")
        info = MeshInspection.read(inspection.stdout)
        surface = [g for g in info.groups if g.dimension == 2]
        volume = [g for g in info.groups if g.dimension == 3]
        if (info.tetrahedra > _TETRAHEDRA_LIMIT or not 2 <= len(surface) <= 512 or
                any(g.tag <= 0 for g in surface) or len(volume) != 1 or volume[0].tag != 1
                or info.minimum_mean_ratio <= 0):
            raise ValueError("Generated mesh is outside the tagged single-solid solver scope.")
        bounds = _read_surface_bounds(work / "bounds.txt", surface)
        # The staging directory is on the destination volume. Publish only after
        # geometric and tag checks, rather than forwarding Gmsh's exit code alone.
        _check_cancel(cancel)
        os.replace(generated, destination)
    return StepConversion(info, bounds)


def main():
    parser = argparse.ArgumentParser(description="Convert one STEP solid to a tagged Toxal Gmsh mesh.")
    parser.add_argument("step", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--size-m", type=float, required=True)
    parser.add_argument("--gmsh", type=Path, help="Trusted installed Gmsh executable")
    parser.add_argument("--runner", type=Path, help="Trusted installed toxal-run executable")
    args = parser.parse_args()
    gmsh = args.gmsh or shutil.which("gmsh")
    runner = args.runner or shutil.which("toxal-run")
    if not gmsh or not runner:
        parser.error("Specify installed Gmsh and toxal-run or add both to PATH.")
    try:
        result = mesh_step(args.step, args.output, args.size_m, Path(gmsh), Path(runner))
    except (OSError, ValueError, subprocess.TimeoutExpired) as error:
        parser.exit(1, f"STEP conversion refused: {error}\n")
    rows = result.inspection.describe("Converted STEP").splitlines()
    rows[0] = f"{args.output.name} · STEP converted to a tagged mesh in metres"
    rows[2] = rows[2].replace("source units", "m")
    rows[3] = rows[3].replace("source units³", "m³")
    rows.extend(f"CAD surface {tag} bounds: {coords}" for tag, coords in result.describe_bounds().items())
    print("\n".join(rows))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
