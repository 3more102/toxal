"""Verify relocated Gmsh example, mesh fixtures, guide, and scientific dataset."""
import argparse
import csv
from collections import defaultdict
from fractions import Fraction
import hashlib
from itertools import combinations
import math
from pathlib import Path
import re
import subprocess
import sys
import tempfile

sys.dont_write_bytecode = True
from verify_tagged_conduction_3d import read_boundary_reports, read_balance


def require(ok, message):
    if not ok:
        raise AssertionError(message)


def native(exe, *args):
    return subprocess.run([str(exe), *map(str, args)], text=True,
                          capture_output=True, timeout=60)


def parse_vtk(path):
    # Independent reader for the actual ASCII P1 conduction artifact.
    lines = path.read_text(encoding="ascii").splitlines()
    require(lines[0] == "# vtk DataFile Version 3.0" and lines[2] == "ASCII", "VTK header")
    tokens = iter(" ".join(lines[3:]).split())

    def expect(s):
        for field in s.split():
            require(next(tokens) == field, f"expected VTK token {field}")

    def finite():
        value = float(next(tokens))
        require(math.isfinite(value), "nonfinite VTK value")
        return value

    expect("DATASET UNSTRUCTURED_GRID POINTS")
    n = int(next(tokens))
    expect("double")
    nodes = [tuple(finite() for _ in range(3)) for _ in range(n)]
    expect("CELLS")
    m = int(next(tokens))
    expect(str(5*m))
    cells = []
    for _ in range(m):
        expect("4")
        cell = tuple(int(next(tokens)) for _ in range(4))
        require(len(set(cell)) == 4 and min(cell) >= 0 and max(cell) < n, "bad tetrahedron")
        cells.append(cell)
    expect(f"CELL_TYPES {m}")
    for _ in cells:
        expect("10")
    expect(f"POINT_DATA {n} SCALARS temperature double 1 LOOKUP_TABLE default")
    temperatures = [finite() for _ in nodes]
    expect(f"CELL_DATA {m} SCALARS material_id int 1 LOOKUP_TABLE default")
    tags = [int(next(tokens)) for _ in cells]
    token = next(tokens)
    if token == "SCALARS":
        expect("heat_generation double 1 LOOKUP_TABLE default")
        require(all(finite() == 0 for _ in cells), "unexpected thermal generation")
        token = next(tokens)
    require(token == "VECTORS", "missing conduction flux")
    expect("heat_flux double")
    fluxes = [tuple(finite() for _ in range(3)) for _ in cells]
    require(next(tokens, None) is None, "trailing VTK data")
    return nodes, cells, temperatures, tags, fluxes


def solve_reference(exe, mesh, target, expected_faces=None):
    strict = native(exe, mesh, "--check-mesh")
    require(strict.returncode != 0 and "not an exterior" in strict.stderr,
            "default importer must reject explicit interior faces")
    result = native(exe, mesh, "--include-interior-interfaces", "--material", "layer one", 2,
                    "--material", "layer two", 6, "--temperature", "hot", 400,
                    "--temperature", "cold", 300, "--flux-report", "--balance-report",
                    "--vtk", target)
    require(result.returncode == 0, result.stderr)
    nodes, cells, temperatures, tags, fluxes = parse_vtk(target)
    owners = defaultdict(list)
    for cell, tag in zip(cells, tags):
        xs = [nodes[i][0] for i in cell]
        require((tag == 11 and max(xs) <= 0.5 + 1e-12) or
                (tag == 22 and min(xs) >= 0.5 - 1e-12), "wrong volume layer")
        for face in combinations(cell, 3):
            owners[tuple(sorted(face))].append(tag)
    interfaces = sum(sorted(tags) == [11,22] for tags in owners.values())
    report = re.search(r"interface tag 77: volume_tags=11,22 faces=(\d+)", result.stdout)
    require(report and int(report[1]) == interfaces and interfaces > 0,
            "physical interface count mismatch")
    if expected_faces is not None:
        require(interfaces == expected_faces, "unexpected installed fixture interface count")
    terr = 0.0
    for p, actual in zip(nodes, temperatures):
        x = Fraction(p[0])
        ref = 400 - 300*(min(x, Fraction(1,2))/2 + max(Fraction(0), x-Fraction(1,2))/6)
        terr = max(terr, abs(actual-float(ref)))
    ferr = max(abs(value-reference) for flux in fluxes
               for value, reference in zip(flux, (300,0,0)))
    boundary = read_boundary_reports(result.stdout)
    require(set(boundary) == {0,101,102}, "interface was misclassified as exterior")
    perr = max(abs(boundary[101][2]+300), abs(boundary[102][2]-300),
               abs(boundary[0][2]), abs(boundary[101][1]-1), abs(boundary[102][1]-1))
    balance = abs(read_balance(result.stdout)["defect"])
    require(terr < 2e-8 and ferr < 2e-7 and perr < 2e-7 and balance < 2e-7,
            f"analytical mismatch T={terr}, flux={ferr}, boundary={perr}, balance={balance}")
    digest = hashlib.sha256(target.read_bytes()).hexdigest()
    print(f"{mesh.name}: {len(nodes)} nodes/{len(cells)} cells/{interfaces} interfaces; "
          f"T {terr:.12g} K; flux {ferr:.12g} W/m2; boundary {perr:.12g}; "
          f"balance {balance:.12g} W; VTK SHA256 {digest}")
    return digest


def compare_dataset(original, replay):
    keys = ("version","nx","ny","nz","k1","k2","hot_K","cold_K",
            "interface_faces","nodes","cells","analytic_q_W_m2")
    fields = {"max_temperature_error_K":2e-8, "max_flux_component_error_W_m2":2e-7,
              "max_boundary_rate_or_area_error":2e-7, "balance_defect_W":2e-7}
    with original.open(newline="") as f:
        a = list(csv.DictReader(f))
    with replay.open(newline="") as f:
        b = list(csv.DictReader(f))
    require(len(a) == len(b) == 24, "reference dataset must have 24 cases")
    for x,y in zip(a,b):
        require(all(x[k] == y[k] for k in keys), "reference case identity mismatch")
        for data in (x,y):
            require(all(0 <= float(data[k]) < upper for k,upper in fields.items()),
                    "scientific error outside declared bound")
    print("Installed dataset and rerun: 24 matching case identities, all 192 error bounds satisfied")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("exe", type=Path)
    parser.add_argument("meshes", type=Path)
    parser.add_argument("docs", type=Path)
    parser.add_argument("verification", type=Path)
    parser.add_argument("--gmsh", type=Path)
    args = parser.parse_args()
    exe, meshes, docs, verification = [p.resolve(strict=True) for p in
                                         (args.exe,args.meshes,args.docs,args.verification)]
    guide = docs / "GMSH_INTERIOR_INTERFACES.md"
    dataset = docs / "verification/gmsh-interior-interfaces/layered-reference.csv"
    require(guide.is_file() and dataset.is_file() and
            "verification/gmsh-interior-interfaces/layered-reference.csv" in guide.read_text(),
            "installed guide or reference link missing")
    require((meshes/"tagged_interface_wall.msh").is_file() and
            (meshes/"gmsh_interface_wall.geo").is_file(), "installed mesh fixtures missing")
    with tempfile.TemporaryDirectory(prefix="toxal-gmsh-sdk-") as td:
        folder = Path(td)
        solve_reference(exe, meshes/"tagged_interface_wall.msh", folder/"fixture.vtk", 2)
        # The inherited synthetic verifier uses assertions; prevent a user's
        # PYTHONOPTIMIZE setting from silently skipping its acceptance checks.
        import os
        env = os.environ.copy()
        env.pop("PYTHONOPTIMIZE", None)
        replay = folder/"layered-reference.csv"
        proc = subprocess.run([sys.executable,"-B",str(verification/"verify_gmsh_interior_interfaces.py"),
                               str(exe),"--csv",str(replay)], env=env, text=True,
                              capture_output=True, timeout=120)
        require(proc.returncode == 0, proc.stderr)
        print(proc.stdout.strip())
        compare_dataset(dataset,replay)
        if args.gmsh:
            gmsh=args.gmsh.resolve(strict=True)
            for fmt in ("msh2","msh41"):
                mesh=folder/f"real-{fmt}.msh"
                proc=native(gmsh,meshes/"gmsh_interface_wall.geo","-3","-format",fmt,
                            "-o",mesh,"-nt",1,"-v",2)
                require(proc.returncode == 0 and mesh.is_file(), proc.stderr)
                solve_reference(exe,mesh,folder/f"real-{fmt}.vtk")
        print("Installed Gmsh SDK reference workflow passed")


if __name__ == "__main__":
    main()
