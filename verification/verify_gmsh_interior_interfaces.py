"""Native imported layered-wall verification, no Gmsh installation required.

Synthetic conforming MSH 2.2/4.1 fixtures. Independent combinatorial owner
classification, plus exact series thermal resistance using Fraction.
"""
import argparse
from collections import defaultdict
from fractions import Fraction
from itertools import combinations
from pathlib import Path
import tempfile
import subprocess
import random
import csv

from verify_tagged_conduction_3d import write_wall, read_fields, read_boundary_reports, read_balance


def mesh_records(temp, nx, ny, nz):
    original = temp / "original.mesh"
    write_wall(original, nx, ny, nz)
    lines = original.read_text().splitlines()
    a, b = lines.index("$Nodes"), lines.index("$EndNodes")
    points = [line.split() for line in lines[a + 2:b]]
    a, b = lines.index("$Elements"), lines.index("$EndElements")
    elements = [(int(line[1]), int(line[3]), tuple(map(int, line[5:])))
                for line in (row.split() for row in lines[a + 2:b])]
    owners = defaultdict(list)
    for kind, tag, vertices in elements:
        if kind == 4:
            for face in combinations(vertices, 3):
                owners[tuple(sorted(face))].append(tag)
    interfaces = [face for face, tags in sorted(owners.items())
                  if sorted(tags) == [11, 22]]
    assert len(interfaces) == 2 * ny * nz
    return points, elements, interfaces


def serialize(path, version, points, elements, interface_faces, *, interface_tag=77, seed=91):
    rng = random.Random(seed)
    records = list(elements) + [(2, interface_tag, f) for f in interface_faces]
    rows = [(k, t, tuple(rng.sample(v, len(v)))) for k, t, v in records]
    rng.shuffle(rows)
    tags = sorted({(2 if k == 2 else 3, tag) for k, tag, _ in rows})
    names = {101: "hot", 102: "cold", 11: "layer one", 22: "layer two", 77: "joint"}
    out = [f"$MeshFormat\n{version} 0 8\n$EndMeshFormat",
           f"$PhysicalNames\n{len(tags)}", *[f'{d} {t} "{names[t]}"' for d, t in tags],
           "$EndPhysicalNames"]
    if version == "2.2":
        out += ["$Nodes", str(len(points)), *[" ".join(p) for p in points],
                "$EndNodes", "$Elements", str(len(rows))]
        out += [f"{i+1} {k} 2 {t} 1 " + " ".join(map(str, v))
                for i, (k, t, v) in enumerate(rows)]
    else:
        groups = defaultdict(list)
        for i, (k, t, v) in enumerate(rows, 1):
            groups[(2 if k == 2 else 3, t, k)].append((i, v))
        surface_tags = [t for d, t in tags if d == 2]
        volume_tags = [t for d, t in tags if d == 3]
        out += ["$Entities", f"0 0 {len(surface_tags)} {len(volume_tags)}"]
        # Synthetic bounding boxes; interface, hot and cold lie on x planes.
        for t in surface_tags:
            x = {101: 0, 102: 1, 77: .5}[t]
            out += [f"{t} {x} 0 0 {x} 1 1 1 {t} 0"]
        for t in volume_tags:
            left, right = (0, .5) if t == 11 else (.5, 1)
            out += [f"{t} {left} 0 0 {right} 1 1 1 {t} 0"]
        # Assign vertices to their corresponding x-plane if a surface exists,
        # or their volume. Shared interface vertices classified on tag 77.
        vertex_groups = defaultdict(list)
        for p in points:
            x = float(p[1])
            if x == 0 and 101 in surface_tags:
                key = (2, 101)
            elif x == 1 and 102 in surface_tags:
                key = (2, 102)
            elif x == .5 and 77 in surface_tags:
                key = (2, 77)
            else:
                key = (3, 11 if x <= .5 else 22)
            vertex_groups[key].append(p)
        ids = [int(p[0]) for p in points]
        out += ["$EndEntities", "$Nodes",
                f"{len(vertex_groups)} {len(points)} {min(ids)} {max(ids)}"]
        for (d, tag), entries in sorted(vertex_groups.items()):
            out += [f"{d} {tag} 0 {len(entries)}", *[p[0] for p in entries],
                    *[" ".join(p[1:]) for p in entries]]
        out += ["$EndNodes", "$Elements", f"{len(groups)} {len(rows)} 1 {len(rows)}"]
        for (d, tag, k), group in sorted(groups.items()):
            out += [f"{d} {tag} {k} {len(group)}",
                    *[f"{i} " + " ".join(map(str, v)) for i,v in group]]
    path.write_text("\n".join(out + ["$EndElements", ""]), encoding="ascii")


def call(exe, mesh, *opts):
    return subprocess.run([str(exe), str(mesh), *map(str, opts)], text=True,
                          capture_output=True, timeout=45, check=False)


def require_ok(proc):
    assert proc.returncode == 0, proc.stderr


def require_reject(proc, reason):
    assert proc.returncode != 0 and reason in proc.stderr, (proc.returncode, proc.stderr)


def qualify(exe, temp, summary):
    rows = []
    total_t = total_flux = total_powers = controls = 0
    for nx, ny, nz in ((2, 1, 1), (4, 2, 3), (8, 3, 2)):
        p, e, f = mesh_records(temp, nx, ny, nz)
        for version in ("2.2", "4.1"):
            mesh = temp / "tagged.msh"
            serialize(mesh, version, p, e, f, seed=nx + (0 if version == "2.2" else 17))
            require_reject(call(exe, mesh, "--check-mesh"), "not an exterior")
            controls += 1
            report = call(exe, mesh, "--include-interior-interfaces", "--check-mesh")
            require_ok(report)
            expected_line = f"  interface tag 77: volume_tags=11,22 faces={len(f)}"
            assert expected_line in report.stdout
            plain = temp / "plain.msh"
            serialize(plain, version, p, e, [], seed=nx)
            no_interface = call(exe, plain, "--include-interior-interfaces", "--check-mesh")
            require_ok(no_interface)
            assert "Explicit interior triangles (metadata only): 0" in no_interface.stdout
            controls += 2
            for k1, k2, hot, cold in ((2, 6, 400, 300), (8, 1, 300, 375),
                                       (1, 1, 350, 350), (1, 64, 420, 280)):
                opts = ["--material", "layer one", k1, "--material", "layer two", k2,
                        "--temperature", "hot", hot, "--temperature", "cold", cold,
                        "--flux-report", "--balance-report", "--jump-report"]
                vtk = temp / "solution.vtk"
                result = call(exe, mesh, "--include-interior-interfaces", *opts, "--vtk", vtk)
                require_ok(result)
                assert expected_line in result.stdout
                assert "physical tag 77:" not in result.stdout
                data1 = vtk.read_bytes()
                repeat = call(exe, mesh, "--include-interior-interfaces", *opts, "--vtk", vtk)
                require_ok(repeat)
                assert repeat.stdout == result.stdout and vtk.read_bytes() == data1
                points, cells, temperatures, flux = read_fields(vtk)
                q = Fraction(hot-cold) / (Fraction(1,2*k1)+Fraction(1,2*k2))
                max_t = max_q = 0.0
                for xyz, actual in zip(points, temperatures):
                    x = Fraction(xyz[0])
                    ref = Fraction(hot) - q * (min(x, Fraction(1,2))/k1 +
                             max(Fraction(0), x-Fraction(1,2))/k2)
                    max_t = max(max_t, abs(actual-float(ref)))
                    total_t += 1
                for field in flux:
                    max_q = max(max_q, abs(field[0]-float(q)), abs(field[1]), abs(field[2]))
                    total_flux += 3
                bd = read_boundary_reports(result.stdout)
                assert 77 not in bd and set(bd) == {0,101,102}
                err_power = max(abs(bd[101][2]+float(q)), abs(bd[102][2]-float(q)),
                                abs(bd[0][2]), abs(bd[101][1]-1), abs(bd[102][1]-1))
                total_powers += 5
                balance = read_balance(result.stdout)
                assert max_t < 2e-8 and max_q < 2e-7 and err_power < 2e-7
                assert abs(balance["defect"]) < 2e-7
                rows.append((version,nx,ny,nz,k1,k2,hot,cold,len(f),len(points),
                             len(cells),float(q),max_t,max_q,err_power,abs(balance["defect"])))
            # Metadata is not a temperature/flux/Robin boundary. A group shared
            # with exterior faces must also fail rather than silently apply only
            # to the exterior subset.
            out = temp / "held.vtk"
            out.write_bytes(b"must survive rejected input")
            for mesh_path, selector in ((mesh, "joint"), (temp / "mixed.msh", "hot")):
                if mesh_path != mesh:
                    serialize(mesh_path, version, p, e, f, interface_tag=101)
                proc = call(exe, mesh_path, "--include-interior-interfaces",
                            "--material", 11, 2, "--material", 22, 6, "--temperature",
                            selector, 320, "--vtk", out)
                require_reject(proc, "also contains an interior triangle")
                assert out.read_bytes() == b"must survive rejected input"
                controls += 1
            orphan = temp / "orphan.msh"
            xyz = {int(row[0]): tuple(float(v) for v in row[1:]) for row in p}
            orphan_face = next(tri for tri in combinations(xyz, 3)
                               if not any(set(tri) <= set(v) for kind, _, v in e if kind == 4)
                               and len(set(xyz[i][0] for i in tri)) > 1)
            serialize(orphan, version, p, e, f + [orphan_face])
            require_reject(call(exe, orphan, "--include-interior-interfaces", "--check-mesh"),
                           "neither an exterior nor a conforming interior")
            controls += 1
    if summary:
        with summary.open("w", newline="") as out:
            writer = csv.writer(out, lineterminator="\n")
            writer.writerow(("version","nx","ny","nz","k1","k2","hot_K","cold_K",
                             "interface_faces","nodes","cells","analytic_q_W_m2",
                             "max_temperature_error_K","max_flux_component_error_W_m2",
                             "max_boundary_rate_or_area_error","balance_defect_W"))
            writer.writerows(rows)
    print(f"{len(rows)} native thermal cases; {total_t} temperature, {total_flux} flux, "
          f"{total_powers} boundary comparisons; {controls} controls; {len(rows)} exact repeat files")
    print(f"Max T {max(r[12] for r in rows):.17g} K; flux {max(r[13] for r in rows):.17g} W/m^2; "
          f"boundary {max(r[14] for r in rows):.17g}; balance {max(r[15] for r in rows):.17g} W")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("exe", type=Path)
    parser.add_argument("--csv", type=Path)
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as folder:
        qualify(args.exe.resolve(), Path(folder), args.csv)
