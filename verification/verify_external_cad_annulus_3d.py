"""Verify an externally meshed STEP annulus with the Toxal steady heat CLI."""

import argparse
import json
import math
from pathlib import Path
import re
import subprocess
import tempfile


def require(ok, message):
    if not ok:
        raise RuntimeError(message)


def prepare_meshes(gmsh, directory):
    gmsh.initialize()
    try:
        gmsh.option.setNumber("General.Terminal", 0)
        gmsh.option.setNumber("General.NumThreads", 1)
        gmsh.model.add("annulus")
        outer = gmsh.model.occ.addCylinder(0, 0, 0, 0, 0, 1, 0.5)
        inner = gmsh.model.occ.addCylinder(0, 0, 0, 0, 0, 1, 0.25)
        gmsh.model.occ.cut([(3, outer)], [(3, inner)])
        gmsh.model.occ.synchronize()
        step = directory / "annulus.step"
        gmsh.write(str(step))
        gmsh.clear()
        gmsh.model.add("imported-annulus")
        gmsh.model.occ.importShapes(str(step))
        gmsh.model.occ.synchronize()
        volumes = gmsh.model.getEntities(3)
        require(len(volumes) == 1, "STEP round-trip changed the number of solids")
        require(abs(gmsh.model.occ.getMass(*volumes[0]) - 3 * math.pi / 16) < 1e-9,
                "STEP round-trip changed the analytic solid volume")
        faces = {"hot": [], "cold": [], "insulated": []}
        for d, tag in gmsh.model.getBoundary(volumes, oriented=False):
            z0, z1 = gmsh.model.getBoundingBox(d, tag)[2::3]
            if max(abs(z0), abs(z1)) < 1e-6:
                name = "hot"
            elif max(abs(z0 - 1), abs(z1 - 1)) < 1e-6:
                name = "cold"
            else:
                name = "insulated"
            faces[name].append(tag)
        require([len(tags) for tags in faces.values()] == [1, 1, 2],
                "Imported STEP did not expose the two caps and two cylindrical walls")
        gmsh.model.addPhysicalGroup(3, [volumes[0][1]], 11, "annulus material")
        for (name, tags), tag in zip(faces.items(), (101, 102, 103)):
            gmsh.model.addPhysicalGroup(2, tags, tag, name)
        gmsh.option.setNumber("Mesh.ElementOrder", 1)
        gmsh.option.setNumber("Mesh.Binary", 0)
        gmsh.option.setNumber("Mesh.MshFileVersion", 4.1)
        meshes = []
        for i, step_size in enumerate((0.18, 0.09)):
            gmsh.model.mesh.clear()
            gmsh.option.setNumber("Mesh.MeshSizeMin", step_size)
            gmsh.option.setNumber("Mesh.MeshSizeMax", step_size)
            gmsh.model.mesh.generate(3)
            mesh = directory / f"annulus-{i}.msh"
            gmsh.write(str(mesh))
            meshes.append(mesh)
        return meshes
    finally:
        gmsh.finalize()


def value(text, label):
    match = re.search(rf"^{re.escape(label)}: (\S+)", text, flags=re.MULTILINE)
    require(match is not None, f"Missing solver metric: {label}")
    return float(match[1])


def nodal_rms(vtk_path):
    fields = vtk_path.read_text(encoding="ascii").split()
    points = fields.index("POINTS")
    count = int(fields[points + 1])
    z = [float(fields[points + 5 + 3 * i]) for i in range(count)]
    start = fields.index("POINT_DATA")
    require(fields[start:start + 8] == [
        "POINT_DATA", str(count), "SCALARS", "temperature", "double", "1", "LOOKUP_TABLE", "default"
    ], "Unexpected point field layout")
    t = [float(x) for x in fields[start + 8:start + 8 + count]]
    require(len(t) == count and all(math.isfinite(x) for x in z + t),
            "Invalid numeric field")
    return math.sqrt(math.fsum((v - (400 - 100 * zz)) ** 2 for v, zz in zip(t, z)) / count)


def verify(runner, workspace, gmsh):
    results = []
    expected_flux = 200 * 3 * math.pi / 16
    meshes = prepare_meshes(gmsh, workspace)
    for i, mesh in enumerate(meshes):
        vtk = workspace / f"annulus-{i}.vtk"
        options = ["--material", "annulus material", "2", "--temperature", "hot", "400",
                   "--temperature", "cold", "300", "--flux", "insulated", "0",
                   "--flux-report", "--balance-report", "--quality-report"]
        base = [str(runner), str(mesh), *options]
        run = subprocess.run(
            base + ["--vtk", str(vtk), "--min-mean-ratio", "0.3"],
            capture_output=True, text=True, check=True, timeout=120,
        )
        result = run.stdout
        flux = {
            int(k): float(f) for k, f in re.findall(
                r"^\s*physical tag (\d+): .*?outward_W=(\S+)", result, flags=re.MULTILINE,
            )
        }
        require(flux.keys() == {101, 102, 103}, "Imported boundary tags did not survive")
        balance = abs(value(result, "FEM signed energy balance defect [W]"))
        error_t = nodal_rms(vtk)
        relative_q = max(abs(flux[101] + expected_flux), abs(flux[102] - expected_flux)) / expected_flux
        min_ratio = value(result, "Minimum mean ratio")
        require(error_t < (0.03, 0.01)[i] and relative_q < 0.002
                and balance < 1e-8 and min_ratio >= 0.3,
                "Imported mesh did not meet the independent thermal or quality limits")
        results.append({
            "tetrahedra": int(value(result, "Mesh tetrahedra")),
            "nodes": int(value(result, "Mesh nodes")), "min_mean_ratio": min_ratio,
            "temperature_rms_K": error_t, "hot_outward_W": flux[101],
            "cold_outward_W": flux[102], "expected_flux_magnitude_W": expected_flux,
            "max_cap_relative_flux_error": relative_q, "fem_balance_defect_W": balance,
        })
    require(results[1]["tetrahedra"] > results[0]["tetrahedra"]
            and results[1]["temperature_rms_K"] < results[0]["temperature_rms_K"],
            "Refinement did not reduce temperature error")
    excluded = workspace / "rejected.vtk"
    rejected = subprocess.run(
        base + ["--vtk", str(excluded), "--min-mean-ratio", "0.5"],
        capture_output=True, text=True, check=False, timeout=120,
    )
    require(rejected.returncode != 0 and "mean-ratio quality gate failed" in rejected.stderr.lower()
            and not excluded.exists(), "Quality rejection did not fail closed")
    return {"gmsh_version": gmsh.__version__, "meshes": results,
            "quality_gate_rejected_before_export": True}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("runner", type=Path, help="Built toxal_gmsh_diffusion_3d executable")
    parser.add_argument("--json", type=Path, help="Optional measured JSON result")
    args = parser.parse_args()
    try:
        import gmsh
    except (ImportError, OSError) as error:
        parser.exit(2, f"External Gmsh Python bindings are required: {error}\n")
    with tempfile.TemporaryDirectory(prefix="toxal-cad-annulus-") as scratch:
        report = verify(args.runner.resolve(strict=True), Path(scratch), gmsh)
    text = json.dumps(report, indent=2) + "\n"
    if args.json is not None:
        args.json.write_text(text, encoding="utf-8")
    print(text, end="")


if __name__ == "__main__":
    main()
