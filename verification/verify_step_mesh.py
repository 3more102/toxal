"""Real optional CAD interoperability test with Gmsh and installed Toxal."""

import argparse
import math
import os
from pathlib import Path
import subprocess
import sys
import tempfile


def run(args, cwd, success=True):
    result = subprocess.run(
        [str(x) for x in args], cwd=cwd, capture_output=True, timeout=90, check=False,
        env=os.environ,
    )
    if (result.returncode == 0) != success:
        raise AssertionError(result)
    return result


def make_step(gmsh, root, name, geometry):
    script = root / "make.geo"
    script.write_text(
        'SetFactory("OpenCASCADE");\n' + geometry + f'\nSave "{name}";\n',
        encoding="ascii",
    )
    run([gmsh, script, "-0", "-v", "2", "-nopopup", "-nt", "1"], root)
    source = root / name
    assert source.exists()
    return source


def tags_on_x_planes(msh, planes):
    lines = msh.read_text(encoding="ascii").splitlines()
    node_start = lines.index("$Nodes") + 2
    node_end = lines.index("$EndNodes")
    coords = {int(row[0]): float(row[1]) for row in
              (line.split() for line in lines[node_start:node_end])}
    el_start = lines.index("$Elements") + 2
    el_end = lines.index("$EndElements")
    groups = {x: set() for x in planes}
    for line in lines[el_start:el_end]:
        _, code, n, *data = map(int, line.split())
        if code == 2 and n >= 1:
            for plane in planes:
                if all(abs(coords[i] - plane) < 1e-12 for i in data[n:]):
                    groups[plane].add(data[0])
    assert all(len(group) == 1 for group in groups.values()), groups
    return [next(iter(groups[x])) for x in planes]


def verify(gmsh, runner):
    with tempfile.TemporaryDirectory(prefix="toxal-step-verification-") as path:
        root = Path(path)
        source = make_step(gmsh, root, "geometry.step", "Box(1) = {0, 0, 0, 100, 60, 40};")
        named = root / "CAD part with spaces.stp"
        named.write_bytes(source.read_bytes())
        original = named.read_bytes()
        msh = root / "verified.msh"
        vtk = root / "thermal.vtk"

        def convert(candidate, size, success=True):
            return run([sys.executable, "-m", "toxal_desktop.step_mesh", candidate, msh,
                        "--gmsh", gmsh, "--runner", runner, "--size-m", size], root, success)

        previous_count = 0
        for size in (".025", ".0125"):
            record = convert(named, size)
            assert b"STEP converted" in record.stdout
            tags = tags_on_x_planes(msh, (0, 0.1))
            report = run([runner, "inspect-mesh", msh], root)
            fields = dict(row.partition(" ")[::2] for row in report.stdout.decode().splitlines()[1:]
                          if not row.startswith("group "))
            assert all(abs(a - b) < 1e-12 for a, b in zip(map(float, fields["bounds_max"].split()),
                                                         (0.1, 0.06, 0.04)))
            assert math.isclose(float(fields["volume"]), 0.00024, rel_tol=1e-12)
            assert int(fields["tetrahedra"]) > previous_count
            previous_count = int(fields["tetrahedra"])
            solved = run([runner, "solve-mesh", msh, "--conductivity", "2", "--temperature",
                          tags[0], "400", "--temperature", tags[1], "300", "--vtk", vtk], root)
            values = dict(row.split() for row in solved.stdout.decode().splitlines()[1:])
            data = vtk.read_text(encoding="ascii").splitlines()
            node_count = int(values["nodes"])
            points = data.index(f"POINTS {node_count} double") + 1
            temperatures = data.index(f"POINT_DATA {node_count}") + 3
            err = max(abs(float(data[temperatures + j]) -
                          (400 - 1000*float(data[points + j].split()[0])))
                      for j in range(node_count))
            flux = data.index("VECTORS heat_flux double") + 1
            flux_err = max(abs(float(v) - e) for row in data[flux:]
                           for v, e in zip(row.split(), (2000, 0, 0)))
            defect = abs(float(values["balance_defect_W"]))
            assert err < 5e-8 and flux_err < 1e-4 and defect < 1e-8, (err, flux_err, defect)
            print(f"h={size} m: {node_count} nodes, {previous_count} tetrahedra; "
                  f"max temperature error={err:.6g} K, max flux error={flux_err:.6g} W/m², "
                  f"balance defect={defect:.6g} W")
        accepted = msh.read_bytes()

        multiple = make_step(gmsh, root, "multiple.step",
                             "Box(1)={0,0,0,100,60,40}; Box(2)={200,0,0,20,20,20};")
        surface = make_step(gmsh, root, "surface.step", "Rectangle(1)={0,0,0,100,60};")
        invalid = root / "not.step"
        invalid.write_text("not STEP", encoding="ascii")
        for candidate, size in ((multiple, ".025"), (surface, ".025"), (invalid, ".025"),
                                (named, ".0001"), (named, "nan")):
            convert(candidate, size, success=False)
            assert msh.read_bytes() == accepted
        assert named.read_bytes() == original
        print("Rejected five invalid conversions without replacing the accepted mesh.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--gmsh", required=True, type=Path)
    parser.add_argument("--runner", required=True, type=Path)
    a = parser.parse_args()
    verify(a.gmsh.resolve(strict=True), a.runner.resolve(strict=True))
