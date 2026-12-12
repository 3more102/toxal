"""Archive the exact accepted input, field, and solver summary."""

import hashlib
import json
from zipfile import ZIP_DEFLATED, ZipFile, ZipInfo


def write_study_bundle(destination, project, field, summary, *, expected):
    manifest = {
        "format": "toxal.study-bundle",
        "version": 1,
        "result_protocol": "TOXAL_RESULT 1",
        "entries": {},
    }
    with ZipFile(destination, "x", compression=ZIP_DEFLATED) as archive:
        for name, path in (("project.toxal", project), ("solution.vtk", field)):
            digest = hashlib.sha256()
            size = 0
            info = ZipInfo(name)
            info.compress_type = ZIP_DEFLATED
            with path.open("rb") as source, archive.open(info, "w") as output:
                while chunk := source.read(65536):
                    size += len(chunk)
                    if size > expected[name]["bytes"]:
                        raise ValueError(f"{name} differs from the accepted study.")
                    output.write(chunk)
                    digest.update(chunk)
            actual = {"bytes": size, "sha256": digest.hexdigest()}
            if actual != expected[name]:
                raise ValueError(f"{name} differs from the accepted study.")
            manifest["entries"][name] = actual
        archive.writestr(ZipInfo("solver-result.txt"), summary)
        manifest["entries"]["solver-result.txt"] = {
            "bytes": len(summary), "sha256": hashlib.sha256(summary).hexdigest(),
        }
        archive.writestr(ZipInfo("manifest.json"), json.dumps(manifest, indent=2, sort_keys=True) + "\n")
