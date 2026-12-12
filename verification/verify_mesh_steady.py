"""Check the installed-runner tagged homogeneous steady thermal reference case."""

import math
from pathlib import Path
import subprocess
import sys
import tempfile


def require(condition, information):
    if not condition:
        raise RuntimeError(information)


def solve(runner, mesh, vtk, tag_a="101", tag_b="102", k="2", *extra):
    return subprocess.run([
        str(runner), "solve-mesh", str(mesh), "--conductivity", k,
        "--temperature", tag_a, "400", "--temperature", tag_b, "300",
        "--vtk", str(vtk), *extra,
    ], capture_output=True, text=True, check=False, timeout=30)


def solve_many(runner, mesh, vtk, temperatures, *extra):
    options = [part for tag, value in temperatures for part in ("--temperature", tag, value)]
    return subprocess.run([
        str(runner), "solve-mesh", str(mesh), "--conductivity", "2",
        *options, "--vtk", str(vtk), *extra,
    ], capture_output=True, text=True, check=False, timeout=30)


def check_field(path):
    fields = path.read_text(encoding="ascii").split()
    i = fields.index("POINTS")
    n = int(fields[i + 1])
    x = [float(fields[i + 3 + 3*j]) for j in range(n)]
    require(n == 12 and len(set(x)) == 3, x)
    start = fields.index("POINT_DATA")
    require(fields[start:start + 8] == [
        "POINT_DATA", str(n), "SCALARS", "temperature", "double", "1", "LOOKUP_TABLE", "default",
    ], fields[start:start + 8])
    temperature = [float(v) for v in fields[start + 8:start + 8 + n]]
    require(max(abs(t - (400 - 100*xj)) for t, xj in zip(temperature, x)) < 1e-9, temperature)
    start = fields.index("CELL_DATA")
    require(fields[start:start + 8] == [
        "CELL_DATA", "12", "SCALARS", "material_id", "int", "1", "LOOKUP_TABLE", "default",
    ], fields[start:start + 8])
    require(fields[start + 8:start + 20] == ["11"] * 6 + ["22"] * 6, fields[start:start + 20])
    start = fields.index("VECTORS")
    require(fields[start:start + 3] == ["VECTORS", "heat_flux", "double"], fields[start:start + 3])
    flux = [float(v) for v in fields[start + 3:]]
    require(len(flux) == 36, flux)
    require(max(abs(q - e) for q, e in zip(flux, [200, 0, 0]*12)) < 1e-8, flux)


def check_result(result):
    require(result.returncode == 0 and not result.stderr, result)
    rows = result.stdout.splitlines()
    require(rows[0] == "TOXAL_MESH_RESULT 1", result)
    values = dict(line.split() for line in rows[1:])
    require(values["nodes"] == values["tetrahedra"] == "12", values)
    require(math.isclose(float(values["min_K"]), 300)
            and math.isclose(float(values["max_K"]), 400), values)
    for metric in ("balance_defect_W", "max_free_residual_W", "residual"):
        require(abs(float(values[metric])) < 1e-9, values)


def verify_rotated_wall(runner, original, root, anisotropic=False):
    """Check world-space covariance on a translated 2 × 3 × 0.5 m wall."""
    basis = ((1/3, 2/3, 2/3), (2/3, 1/3, -2/3), (-2/3, 2/3, -1/3))
    origin = (11, -7, 4)
    length, width, height = 2, 3, .5
    records = original.splitlines()
    start = records.index("$Nodes") + 2
    stop = records.index("$EndNodes")
    for row in range(start, stop):
        node, x, y, z = records[row].split()
        local = (float(x)*length, float(y)*width, float(z)*height)
        world = (o + math.fsum(u*e[j] for u, e in zip(local, basis))
                 for j, o in enumerate(origin))
        records[row] = " ".join([node, *(format(v, ".17g") for v in world)])
    mesh = root / "rotated asymmetric wall.msh"
    vtk = root / "rotated asymmetric wall.vtk"
    mesh.write_text("\n".join(records) + "\n", encoding="ascii")
    if anisotropic:
        # R diag(4,2,3) Rᵀ, expanded in world axes. The axial eigenvalue
        # doubles flux compared with the scalar control but not temperature.
        tensor = [format(v, ".17g") for v in (8/3, 10/3, 3, 0, 2/3, 2/3)]
        command = [str(runner), "solve-mesh", str(mesh), "--conductivity-tensor",
                   *tensor, "--temperature", "101", "400", "--temperature", "102", "300",
                   "--vtk", str(vtk), "--report-surface-flux"]
        run = subprocess.run(command, capture_output=True, text=True, check=False, timeout=30)
        flux_magnitude = 200
    else:
        run = solve(runner, mesh, vtk, "101", "102", "2", "--report-surface-flux")
        flux_magnitude = 100
    require(run.returncode == 0 and not run.stderr, run)
    values = vtk.read_text(encoding="ascii").split()
    points = values.index("POINTS")
    n = int(values[points+1])
    require(n == 12 and values[points+2] == "double", values[points:points+3])
    xyz = [tuple(map(float, values[j:j+3])) for j in range(points+3, points+3+3*n, 3)]
    field = values.index("POINT_DATA")
    require(values[field:field+8] == [
        "POINT_DATA", str(n), "SCALARS", "temperature", "double", "1", "LOOKUP_TABLE", "default",
    ], values[field:field+8])
    temperature = tuple(map(float, values[field+8:field+8+n]))
    axial = [math.fsum((x-o)*e for x, o, e in zip(p, origin, basis[0])) for p in xyz]
    temperature_error = max(abs(t-(400-50*x)) for t, x in zip(temperature, axial))
    require(temperature_error < 1e-9, temperature_error)

    flux_start = values.index("VECTORS")
    require(values[flux_start:flux_start+3] == ["VECTORS", "heat_flux", "double"],
            values[flux_start:flux_start+3])
    flux = tuple(map(float, values[flux_start+3:]))
    require(len(flux) == 36, len(flux))
    flux_error = max(abs(v-flux_magnitude*basis[0][i % 3]) for i, v in enumerate(flux))
    require(flux_error < 1e-8, flux_error)

    lines = run.stdout.splitlines()
    require(lines[:1] == ["TOXAL_MESH_RESULT 1"], lines)
    summary = dict(line.split() for line in lines[1:9])
    for metric in ("balance_defect_W", "max_free_residual_W", "residual"):
        require(abs(float(summary[metric])) < 1e-9, summary)
    surface_rows = [line.split() for line in lines[9:]]
    # Caps each have 3 × 0.5 m². Outward q at hot is negative.
    require(len(surface_rows) == 3, surface_rows)
    power_errors = []
    for row, (tag, count, area, watts) in zip(surface_rows, [
            (0, 16, 14, 0), (101, 2, 1.5, -1.5*flux_magnitude),
            (102, 2, 1.5, 1.5*flux_magnitude)]):
        require(len(row) == 5 and row[:3] == ["raw_p1_surface_flux", str(tag), str(count)]
                and abs(float(row[3])-area) < 1e-12 and abs(float(row[4])-watts) < 1e-8,
                row)
        power_errors.append(abs(float(row[4])-watts))
    material = "tensor" if anisotropic else "scalar"
    print(f"Rotated wall ({material}): max temperature {temperature_error:.3g} K, "
          f"vector flux component {flux_error:.3g} W/m², "
          f"group heat rate {max(power_errors):.3g} W errors.")


def verify_sheared_tensor_wall(runner, original, root):
    """Check an off-axis heat vector tangent to every natural boundary."""
    # Map (x,y,z) -> (x,y+x/2,z-x/4). With K=A diag(2,3,4) Aᵀ,
    # T=400-100x gives q=(200,100,-50), parallel to the sheared axis.
    # Unlike a rotated eigenvector wall, q is not parallel to -grad(T).
    for label, midplane_x in (
        ("regular", (.5, .5, .5, .5)),
        ("irregular", (.29, .38, .57, .71)),
    ):
        records = original.splitlines()
        for i in range(records.index("$Nodes")+2, records.index("$EndNodes")):
            node, *coords = records[i].split()
            x, y, z = map(float, coords)
            if x == .5:
                x = midplane_x[int(2*y+z)]
            records[i] = f"{node} {x:.17g} {y+x/2:.17g} {z-x/4:.17g}"
        mesh = root / f"sheared {label} wall.msh"
        vtk = root / f"sheared {label} wall.vtk"
        mesh.write_text("\n".join(records)+"\n", encoding="ascii")

        def run_tensor(xy, xz):
            result = subprocess.run([
                str(runner), "solve-mesh", str(mesh), "--conductivity-tensor",
                "2", "3.5", "4.125", xy, xz, "-.25",
                "--temperature", "101", "400", "--temperature", "102", "300",
                "--vtk", str(vtk), "--report-surface-flux",
            ], capture_output=True, text=True, check=False, timeout=30)
            require(result.returncode == 0 and not result.stderr, result)
            return result

        def errors():
            values = vtk.read_text(encoding="ascii").split()
            points, data = values.index("POINTS"), values.index("POINT_DATA")
            require(int(values[points+1]) == int(values[data+1]) == 12, values)
            x = tuple(map(float, values[points+3:points+3+3*12:3]))
            temperatures = tuple(map(float, values[data+8:data+20]))
            flux_start = values.index("VECTORS")
            require(values[flux_start:flux_start+3] == ["VECTORS", "heat_flux", "double"],
                    values[flux_start:flux_start+3])
            flux = tuple(map(float, values[flux_start+3:]))
            require(len(flux) == 36, len(flux))
            return (max(abs(t-(400-100*u)) for t, u in zip(temperatures, x)),
                    max(abs(q-e) for q, e in zip(flux, (200, 100, -50)*12)))

        run = run_tensor("1", "-.5")
        t_error, q_error = errors()
        require(t_error < 1e-9 and q_error < 1e-8, (label, t_error, q_error))
        lines = run.stdout.splitlines()
        require(lines[:1] == ["TOXAL_MESH_RESULT 1"], lines)
        summary = dict(line.split() for line in lines[1:9])
        for metric in ("balance_defect_W", "max_free_residual_W", "residual"):
            require(abs(float(summary[metric])) < 1e-9, summary)
        rows = [line.split() for line in lines[9:]]
        area = 2*(math.hypot(1,.5)+math.hypot(1,.25))
        require(len(rows) == 3, rows)
        power_errors = []
        for row, (tag, count, area_ref, power) in zip(rows, [
                (0, 16, area, 0), (101, 2, 1, -200), (102, 2, 1, 200)]):
            require(len(row) == 5 and row[:3] == ["raw_p1_surface_flux", str(tag), str(count)]
                    and abs(float(row[3])-area_ref) < 1e-12 and abs(float(row[4])-power) < 1e-8,
                    row)
            power_errors.append(abs(float(row[4])-power))

        # Solve another valid SPD system but remove its x-to-y/z coupling.
        # Balance can still be excellent, so the vector field oracle must detect it.
        control = dict(line.split() for line in run_tensor("0", "0").stdout.splitlines()[1:9])
        require(abs(float(control["balance_defect_W"])) < 1e-9, control)
        _, wrong_flux = errors()
        require(wrong_flux > 1, (label, wrong_flux))
        print(f"Sheared tensor wall ({label}): max temperature {t_error:.3g} K, "
              f"flux component {q_error:.3g} W/m², group rate {max(power_errors):.3g} W; "
              f"uncoupled control flux error {wrong_flux:.3g} W/m².")


def verify(runner, fixture):
    with tempfile.TemporaryDirectory(prefix="toxal-mesh-reference-") as directory:
        root = Path(directory)
        mesh = root / "mesh with spaces.msh"
        original = fixture.read_text(encoding="ascii")
        mesh.write_text(original, encoding="ascii")
        vtk = root / "solution.vtk"
        vtk.write_text("preexisting result", encoding="ascii")
        result = solve(runner, mesh, vtk, "101", "102", "2", "--min-mean-ratio", "0.1")
        check_result(result)
        check_field(vtk)
        preexisting = vtk.read_bytes()

        named = root / "named mesh.msh"
        name_records = (
            '$PhysicalNames\n3\n2 101 "Hot side"\n2 102 "Café cold"\n3 11 "Hot side"\n'
            '$EndPhysicalNames\n'
        )
        named.write_text(original.replace("$Nodes\n", name_records + "$Nodes\n"),
                         encoding="utf-8")
        named_result = solve(runner, named, vtk, "Hot side", "Café cold",
                             "2", "--min-mean-ratio", "0.1")
        check_result(named_result)
        require(named_result.stdout == result.stdout and vtk.read_bytes() == preexisting,
                "Named solve must match numeric-tag summary and VTK byte for byte.")
        mixed = solve(runner, named, vtk, "101", "Café cold")
        check_result(mixed)
        require(vtk.read_bytes() == preexisting, "Mixed tag/name altered the VTK result.")

        ambiguous = root / "ambiguous names.msh"
        ambiguous.write_text(named.read_text(encoding="utf-8").replace("Café cold", "Hot side"),
                             encoding="utf-8")
        volume_only = root / "volume name.msh"
        volume_only.write_text(named.read_text(encoding="utf-8").replace('3 11 "Hot side"', '3 11 "Volume only"'),
                               encoding="utf-8")

        floating = root / "floating.msh"
        floating.write_text(original.replace(
            "$Nodes\n12\n", "$Nodes\n16\n200 2 0 0\n201 3 0 0\n202 2 1 0\n203 2 0 1\n",
        ).replace("$Elements\n16\n", "$Elements\n17\n").replace(
            "$EndElements", "17 4 2 33 1 200 201 202 203\n$EndElements",
        ), encoding="ascii")
        split = root / "split hot face.msh"
        split.write_text(named.read_text(encoding="utf-8").replace(
            '$PhysicalNames\n3\n', '$PhysicalNames\n4\n2 103 "Second hot face"\n',
        ).replace("2 2 2 101 1 10 73 52", "2 2 2 103 1 10 73 52"), encoding="utf-8")
        for tags in (
            [("Hot side", "400"), ("Café cold", "300"), ("Second hot face", "400")],
            [("103", "400"), ("102", "300"), ("101", "400")],
        ):
            multi = solve_many(runner, split, vtk, tags, "--min-mean-ratio", "0.1")
            require(multi.returncode == 0 and multi.stdout == result.stdout
                    and vtk.read_bytes() == preexisting,
                    "Splitting a face or reordering prescriptions changed the solution.")
        report = solve_many(runner, split, vtk, [
            ("Hot side", "400"), ("Café cold", "300"), ("Second hot face", "400"),
        ], "--report-surface-flux", "--min-mean-ratio", "0.1")
        require(report.returncode == 0 and not report.stderr, report)
        require(report.stdout.startswith(result.stdout) and vtk.read_bytes() == preexisting,
                "The optional report changed the temperature result.")
        rows = [row.split() for row in report.stdout[len(result.stdout):].splitlines()]
        expected = [(0, 16, 4, 0), (101, 1, .5, -100), (102, 2, 1, 200),
                    (103, 1, .5, -100)]
        require(len(rows) == len(expected), rows)
        for row, (tag, count, area, power) in zip(rows, expected):
            require(len(row) == 5 and row[:3] == ["raw_p1_surface_flux", str(tag), str(count)]
                    and abs(float(row[3])-area) < 1e-12 and abs(float(row[4])-power) < 1e-8,
                    row)
        print("P1 outward surface powers (tag, triangles, m², W):", [row[1:] for row in rows])

        separate = root / "third component surface.msh"
        separate.write_text(floating.read_text(encoding="ascii").replace(
            "$Elements\n17\n", "$Elements\n18\n",
        ).replace("$EndElements", "18 2 2 103 1 200 201 202\n$EndElements"),
            encoding="ascii")
        distinct_vtk = root / "three temperatures.vtk"
        distinct = solve_many(runner, separate, distinct_vtk,
                              [("101", "400"), ("102", "300"), ("103", "350")])
        require(distinct.returncode == 0 and not distinct.stderr, distinct)
        values = distinct_vtk.read_text(encoding="ascii").split()
        start = values.index("POINT_DATA")
        require(values[start+1] == "16", "Missing nodes in the third-temperature solve.")
        temps = [float(v) for v in values[start+8:start+24]]
        points = values.index("POINTS")
        xs = [float(values[points+3+3*j]) for j in range(16)]
        require(max(abs(t-(350 if x >= 2 else 400-100*x)) for x,t in zip(xs,temps)) < 1e-9,
                temps)

        conflicting = root / "conflicting.msh"
        conflicting.write_text(original.replace(
            "3 2 2 102 1 24 45 87", "3 2 2 102 1 10 17 38",
        ), encoding="ascii")
        same = root / "input.vtk"
        same.write_text(original, encoding="ascii")
        for failure, diagnostic in (
            (solve(runner, mesh, vtk, "101", "999"), "select exterior"),
            (solve(runner, mesh, vtk, "101", "101"), "distinct temperature"),
            (solve(runner, named, vtk, "101", "Hot side"), "distinct temperature"),
            (solve(runner, ambiguous, vtk, "Hot side", "102"), "Ambiguous Gmsh"),
            (solve(runner, volume_only, vtk, "Volume only", "102"), "Unknown Gmsh"),
            (solve(runner, named, vtk, "hot side", "102"), "Unknown Gmsh"),
            (solve(runner, named, vtk, "0", "102"), "positive integer"),
            (solve(runner, mesh, vtk, "101", "102", "nan"), "finite and positive"),
            (solve(runner, mesh, vtk, "101", "102", "1e308"), "overflow"),
            (solve(runner, mesh, vtk, "101", "102", "2", "--min-mean-ratio", "1"), "quality gate"),
            (solve_many(runner, split, vtk, [("101", "400"), ("102", "300"), ("Hot side", "400")]),
             "distinct temperature"),
            (solve_many(runner, split, vtk, [("101", "400"), ("102", "300"), ("999", "400")]),
             "select exterior"),
            (solve_many(runner, split, vtk, [("101", "400"), ("102", "300"), ("103", "390")]),
             "Conflicting Dirichlet values"),
            (solve_many(runner, split, vtk, [("101", "400"), ("102", "300"), ("103", "nan")]),
             "finite and positive"),
            (solve(runner, mesh, vtk, "101", "102", "2", "--report-surface-flux",
                   "--report-surface-flux"), "repeated"),
            (solve(runner, floating, vtk), "Unanchored thermal component"),
            (solve(runner, conflicting, vtk), "Conflicting Dirichlet values"),
            (solve(runner, same, same), "distinct from the input mesh"),
        ):
            require(failure.returncode == 1 and not failure.stdout and diagnostic.casefold() in failure.stderr.casefold(), failure)
            require(vtk.read_bytes() == preexisting, "Failed solve replaced the previous VTK.")
        malformed = subprocess.run([
            str(runner), "solve-mesh", str(split), "--conductivity", "2",
            "--temperature", "101", "400", "--temperature", "102", "300",
            "--temperature", "103", "--vtk", str(vtk),
        ], capture_output=True, text=True, check=False, timeout=30)
        require(malformed.returncode != 0 and not malformed.stdout
                and vtk.read_bytes() == preexisting, malformed)
        require(same.read_text(encoding="ascii") == original, "Mesh input was changed.")
        verify_rotated_wall(runner, original, root)
        verify_rotated_wall(runner, original, root, anisotropic=True)
        verify_sheared_tensor_wall(runner, original, root)
        for args, error in (
            (["0", "1", "1", "0", "0", "0"], "diagonals"),
            (["1", "1", "1", "2", "0", "0"], "cross terms"),
            (["1", "1", "1", ".9", ".9", "-.9"], "positive definite"),
            (["1", "1", "1", "nan", "0", "0"], "finite numbers"),
            (["1", "1", "1", "0", "0"], "finite numbers"),
            (["1", "1", "1", "0", "0", "0", "--conductivity", "2"], "temperature"),
        ):
            failure = subprocess.run([
                str(runner), "solve-mesh", str(mesh), "--conductivity-tensor", *args,
                "--temperature", "101", "400", "--temperature", "102", "300", "--vtk", str(vtk),
            ], capture_output=True, text=True, check=False, timeout=30)
            require(failure.returncode == 1 and not failure.stdout and error in failure.stderr, failure)
            require(vtk.read_bytes() == preexisting, "Invalid tensor replaced the previous VTK.")
    print("Installed mesh solver matched all affine temperatures/fluxes, preserved tags and rejected invalid cases.")


if __name__ == "__main__":
    verify(Path(sys.argv[1]).resolve(), Path(sys.argv[2]).resolve())
