"""Export and reproduce an accepted imported-mesh study with a trusted runner."""

import argparse
from dataclasses import asdict, dataclass
import hashlib
import json
import math
from pathlib import Path
import re
import subprocess
import tempfile
from zipfile import BadZipFile, ZIP_DEFLATED, ZipFile, ZipInfo

from .mesh_result import MeshField, MeshSummary


_FORMAT = "toxal.imported-thermal-study"
_LIMITS = {"input.msh": 16 * 1024**2, "solution.vtk": 128 * 1024**2, "solver-result.txt": 4096}
_MANIFEST = "manifest.json"
_MANIFEST_LIMIT = 4096
MAX_TEMPERATURE_SURFACES = 16
TENSOR_COMPONENTS = ("XX", "YY", "ZZ", "XY", "XZ", "YZ")
_REAL = re.compile(r"[+-]?(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[eE][+-]?[0-9]+)?")


def _finite_number(value):
    return (isinstance(value, str) and len(value) <= 64 and _REAL.fullmatch(value)
            and math.isfinite(float(value)))


@dataclass(frozen=True)
class MeshSettings:
    conductivity: str | None
    tag_a: str
    temperature_a: str
    tag_b: str
    temperature_b: str
    additional: tuple[tuple[str, str], ...] = ()
    conductivity_tensor: tuple[str, ...] = ()

    def boundaries(self):
        return ((self.tag_a, self.temperature_a), (self.tag_b, self.temperature_b), *self.additional)

    def __post_init__(self):
        if (not isinstance(self.additional, tuple) or len(self.additional) > MAX_TEMPERATURE_SURFACES - 2
                or any(not isinstance(item, tuple) or len(item) != 2 for item in self.additional)):
            raise ValueError("Invalid additional temperature surfaces.")
        boundaries = self.boundaries()
        if not isinstance(self.conductivity_tensor, tuple):
            raise ValueError("Invalid conductivity tensor.")
        if self.conductivity_tensor:
            if (self.conductivity is not None or len(self.conductivity_tensor) != len(TENSOR_COMPONENTS)
                    or not all(map(_finite_number, self.conductivity_tensor))):
                raise ValueError("Supply six finite conductivity tensor components, without a scalar.")
            if any(float(v) <= 0 for v in self.conductivity_tensor[:3]):
                raise ValueError("Conductivity tensor diagonals must be positive.")
            # The installed solver checks numerical positive definiteness
            # before loading the mesh or writing any result.
        elif not _finite_number(self.conductivity) or float(self.conductivity) <= 0:
            raise ValueError("Conductivity must be positive and finite.")
        for _, value in boundaries:
            if not _finite_number(value) or float(value) <= 0:
                raise ValueError("Absolute temperatures must be positive and finite.")
        tags = set()
        for tag, _ in boundaries:
            if (not isinstance(tag, str) or not re.fullmatch(r"[0-9]{1,10}", tag)
                    or not 1 <= int(tag) <= 2_147_483_647):
                raise ValueError("Choose different positive exterior surface tags.")
            if int(tag) in tags:
                raise ValueError("Choose different positive exterior surface tags.")
            tags.add(int(tag))

    def arguments(self, mesh, vtk):
        args = ["solve-mesh", str(mesh)]
        if self.conductivity_tensor:
            args.extend(("--conductivity-tensor", *self.conductivity_tensor))
        else:
            args.extend(("--conductivity", self.conductivity))
        for tag, temperature in self.boundaries():
            args.extend(("--temperature", tag, temperature))
        return [*args, "--vtk", str(vtk)]


def _copy_digest(source, destination, limit):
    digest = hashlib.sha256()
    size = 0
    while chunk := source.read(65536):
        size += len(chunk)
        if size > limit:
            raise ValueError("Imported study entry exceeds its size limit.")
        digest.update(chunk)
        if destination is not None:
            destination.write(chunk)
    if not size:
        raise ValueError("Imported study has an empty entry.")
    return {"bytes": size, "sha256": digest.hexdigest()}


def _digest_bytes(payload):
    return {"bytes": len(payload), "sha256": hashlib.sha256(payload).hexdigest()}


def field_digest(field):
    with field.open("rb") as source:
        return _copy_digest(source, None, _LIMITS["solution.vtk"])


def write_mesh_bundle(destination, mesh, field, settings, summary, input_sha, accepted_vtk):
    MeshSummary.read(summary)
    raw_settings = asdict(settings)
    if settings.conductivity_tensor:
        version = 3
    else:
        version = 2 if settings.additional else 1
        del raw_settings["conductivity_tensor"]
        if version == 1:
            del raw_settings["additional"]
    manifest = {"format": _FORMAT, "version": version,
                "result_protocol": "TOXAL_MESH_RESULT 1", "settings": raw_settings, "entries": {}}
    with ZipFile(destination, "x") as archive:
        for name, path in (("input.msh", mesh), ("solution.vtk", field)):
            info = ZipInfo(name)
            info.compress_type = ZIP_DEFLATED
            with path.open("rb") as source, archive.open(info, "w") as output:
                manifest["entries"][name] = _copy_digest(source, output, _LIMITS[name])
        if manifest["entries"]["input.msh"]["sha256"] != input_sha:
            raise ValueError("Snapshot differs from the accepted mesh.")
        if manifest["entries"]["solution.vtk"] != accepted_vtk:
            raise ValueError("VTK differs from the accepted field.")
        archive.writestr(ZipInfo("solver-result.txt"), summary)
        manifest["entries"]["solver-result.txt"] = _digest_bytes(summary)
        archive.writestr(ZipInfo(_MANIFEST), json.dumps(manifest, sort_keys=True, indent=2) + "\n")


def _unique_keys(pairs):
    result = {}
    for key, value in pairs:
        if key in result:
            raise ValueError("Duplicate field in imported study manifest.")
        result[key] = value
    return result


def _check_manifest(manifest):
    if (not isinstance(manifest, dict) or set(manifest) !=
            {"format", "version", "result_protocol", "settings", "entries"}
            or manifest["format"] != _FORMAT or type(manifest["version"]) is not int
            or manifest["version"] not in (1, 2, 3) or manifest["result_protocol"] != "TOXAL_MESH_RESULT 1"
            or not isinstance(manifest["entries"], dict) or set(manifest["entries"]) != set(_LIMITS)
            or not isinstance(manifest["settings"], dict)):
        raise ValueError("Unsupported or incomplete imported study manifest.")
    for name, entry in manifest["entries"].items():
        if (not isinstance(entry, dict) or set(entry) != {"bytes", "sha256"}
                or type(entry["bytes"]) is not int or not 0 < entry["bytes"] <= _LIMITS[name]
                or not isinstance(entry["sha256"], str)
                or not re.fullmatch(r"[0-9a-f]{64}", entry["sha256"])):
            raise ValueError(f"Invalid manifest entry for {name}.")
    settings = dict(manifest["settings"])
    fields = set(MeshSettings.__dataclass_fields__)
    version = manifest["version"]
    if version < 3:
        fields.remove("conductivity_tensor")
    if version == 1:
        fields.remove("additional")
    if set(settings) != fields:
        raise ValueError("Unsupported or incomplete imported study settings.")
    if version >= 2:
        additional = settings["additional"]
        minimum = 1 if version == 2 else 0
        if (not isinstance(additional, list) or not minimum <= len(additional) <= MAX_TEMPERATURE_SURFACES - 2
                or any(not isinstance(row, list) or len(row) != 2 for row in additional)):
            raise ValueError("Invalid additional temperature surfaces.")
        settings["additional"] = tuple(tuple(row) for row in additional)
    if version == 3:
        tensor = settings["conductivity_tensor"]
        if not isinstance(tensor, list) or len(tensor) != len(TENSOR_COMPONENTS):
            raise ValueError("Invalid conductivity tensor in imported study settings.")
        settings["conductivity_tensor"] = tuple(tensor)
    return MeshSettings(**settings)


def replay(bundle, runner):
    if bundle.stat().st_size > sum(_LIMITS.values()) + 1024**2:
        raise ValueError("Imported study ZIP is too large.")
    with tempfile.TemporaryDirectory(prefix="toxal-mesh-replay-") as directory:
        stage = Path(directory)
        mesh, vtk = stage / "input.msh", stage / "replayed.vtk"
        with ZipFile(bundle) as archive:
            names = archive.namelist()
            if len(names) != len(_LIMITS) + 1 or set(names) != {*_LIMITS, _MANIFEST}:
                raise ValueError("Unexpected, missing or duplicate study archive entries.")
            if not 0 < archive.getinfo(_MANIFEST).file_size <= _MANIFEST_LIMIT:
                raise ValueError("Invalid imported study manifest size.")
            with archive.open(_MANIFEST) as source:
                data = source.read(_MANIFEST_LIMIT + 1)
            if len(data) > _MANIFEST_LIMIT:
                raise ValueError("Oversized imported study manifest.")
            manifest = json.loads(data.decode("utf-8"), object_pairs_hook=_unique_keys)
            settings = _check_manifest(manifest)
            entries = manifest["entries"]
            for name, entry in entries.items():
                if archive.getinfo(name).file_size != entry["bytes"]:
                    raise ValueError(f"Archived {name} has the wrong size.")
                with archive.open(name) as source:
                    if name == "input.msh":
                        with mesh.open("xb") as output:
                            actual = _copy_digest(source, output, _LIMITS[name])
                    elif name == "solver-result.txt":
                        raw_summary = source.read(_LIMITS[name] + 1)
                        actual = _digest_bytes(raw_summary)
                    else:
                        actual = _copy_digest(source, None, _LIMITS[name])
                if actual != entry:
                    raise ValueError(f"Archived {name} has a digest mismatch.")
        # The archive cannot choose a program, switch protocol or supply extra arguments.
        MeshSummary.read(raw_summary)
        run = subprocess.run([str(runner.resolve(strict=True)), *settings.arguments(mesh, vtk)],
                             capture_output=True, check=False, timeout=120)
        if run.returncode:
            raise ValueError("Replay solver failed: " + run.stderr[:1024].decode("utf-8", "replace"))
        if run.stdout != raw_summary:
            raise ValueError("Solver summary differs from the original study.")
        summary = MeshSummary.read(run.stdout)
        with vtk.open("rb") as source:
            if _copy_digest(source, None, _LIMITS["solution.vtk"]) != entries["solution.vtk"]:
                raise ValueError("Replayed VTK differs from the original study.")
        MeshField.validate(vtk, summary)
        return entries["solution.vtk"]["sha256"]


def main():
    parser = argparse.ArgumentParser(description="Verify and exactly replay an imported Toxal study ZIP.")
    parser.add_argument("bundle", type=Path)
    parser.add_argument("--runner", required=True, type=Path, help="Path to a trusted installed toxal-run")
    args = parser.parse_args()
    try:
        digest = replay(args.bundle, args.runner)
    except (ValueError, OSError, BadZipFile, subprocess.TimeoutExpired, RuntimeError) as error:
        parser.exit(1, f"Replay refused: {error}\n")
    print(f"Exact solver summary and VTK match. VTK SHA-256 {digest}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
