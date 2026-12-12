#!/usr/bin/env python3
"""End-to-end verification of imported, tagged transient 3D thermal studies."""

import csv
import math
from pathlib import Path
import re
import subprocess
import sys
import tempfile
import xml.etree.ElementTree as ET


def invoke(exe, mesh, *args, good=True):
    run = subprocess.run([str(exe), str(mesh), *map(str, args)],
                         capture_output=True, text=True, check=False)
    if good and run.returncode:
        raise AssertionError("CLI failed: " + run.stderr + "\n" + run.stdout)
    if not good and run.returncode == 0:
        raise AssertionError("CLI accepted invalid inputs: " + str(args))
    return run.stdout


def report_number(text, key):
    match = re.search(r"\b" + re.escape(key) +
                      r"\s+([-+0-9.eE]+)", text)
    if match is None:
        raise AssertionError("Missing " + key + " from report:\n" + text)
    value = float(match.group(1))
    if not math.isfinite(value):
        raise AssertionError("Non-finite " + key)
    return value


def temperatures(path):
    vtk = path.read_text(encoding="utf-8")
    match = re.search(r"POINT_DATA\s+(\d+)\s+SCALARS\s+temperature\s+"
                      r"\w+(?:\s+\d+)?\s+LOOKUP_TABLE\s+default\s+",
                      vtk, re.IGNORECASE)
    if match is None:
        raise AssertionError("VTK missing nodal temperature field")
    count = int(match.group(1))
    fields = vtk[match.end():].split()
    values = [float(item) for item in fields[:count]]
    if len(values) != count or not all(map(math.isfinite, values)):
        raise AssertionError("Malformed VTK temperatures")
    if "CELL_DATA" not in vtk or "material_id" not in vtk:
        raise AssertionError("VTK missing cell material data")
    if "heat_generation" not in vtk or "heat_flux" not in vtk:
        raise AssertionError("VTK missing cell heating or heat-flux data")
    return values


def verify_series(exe, mesh, args, pvd):
    report = invoke(exe, mesh, *args, "--vtk-series", pvd)
    assert abs(report_number(report, "final_time") - 0.5) < 1e-12
    assert report_number(report, "max_abs_energy_balance_residual") < 1e-7

    root = ET.parse(pvd).getroot()
    assert root.tag == "VTKFile" and root.get("type") == "Collection"
    datasets = root.findall("./Collection/DataSet")
    assert len(datasets) == 6  # projected initial state plus five solved steps

    original_names = []
    original_points = None
    for index, dataset in enumerate(datasets):
        expected_name = f"uniform_heat_{index:06d}.vtk"
        assert dataset.get("file") == expected_name
        assert dataset.get("group") == ""
        time = float(dataset.attrib["timestep"])
        expected_time = 0.1 * index
        assert math.isclose(time, expected_time, rel_tol=0.0, abs_tol=1e-14)
        frame = pvd.parent / expected_name
        assert frame.is_file()
        text = frame.read_text(encoding="utf-8")
        point_match = re.search(r"POINTS\s+(\d+)\s+\w+\s+", text)
        if point_match is None:
            raise AssertionError("VTK frame has no point geometry")
        point_count = int(point_match.group(1))
        point_tokens = text[point_match.end():].split()
        points = tuple(tuple(map(float, point_tokens[i:i + 3]))
                       for i in range(0, 3 * point_count, 3))
        if len(points) != point_count or not all(
            len(point) == 3 and all(map(math.isfinite, point)) for point in points
        ):
            raise AssertionError("Malformed VTK point geometry")
        if original_points is None:
            original_points = points
        elif points != original_points:
            raise AssertionError("Mesh geometry changed between transient frames")

        values = temperatures(frame)
        expected_temperature = 300.0 + 2.0 * expected_time
        if max(abs(value - expected_temperature) for value in values) > 1e-7:
            raise AssertionError(
                f"Frame {index} disagrees with analytical T(t)=300+2t"
            )
        original_names.append(expected_name)

    # A second run must not truncate an existing collection or any of its frames.
    invoke(exe, mesh, *args, "--vtk-series", pvd, good=False)
    assert ET.parse(pvd).getroot().tag == "VTKFile"
    assert all((pvd.parent / name).is_file() for name in original_names)


def verify_exclusive_publication(exe, mesh, args, directory):
    # Even two successful numerical solves targeting the same names must
    # leave a collection from only one writer, not mixed temperature frames.
    pvd = directory / "shared-output.pvd"
    initial_index = args.index("--initial") + 1
    processes = []
    for initial in (300, 310):
        command = list(args)
        command[initial_index] = initial
        processes.append(subprocess.Popen(
            [str(exe), str(mesh), *map(str, command), "--vtk-series", str(pvd)],
            stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL,
        ))
    try:
        codes = [process.wait(timeout=30) for process in processes]
    finally:
        for process in processes:
            if process.poll() is None:
                process.kill()
                process.wait()
    assert codes.count(0) == 1, codes
    initial = (300, 310)[codes.index(0)]
    frames = ET.parse(pvd).getroot().findall("./Collection/DataSet")
    assert len(frames) == 6
    for i, frame in enumerate(frames):
        values = temperatures(directory / frame.attrib["file"])
        assert max(abs(t - (initial + .2 * i)) for t in values) < 1e-7
    assert not list(directory.glob("shared-output*.tmp.*"))

    # Symlink creation on Windows requires Developer Mode or elevated
    # permissions. All platforms still exercise the two native writers.
    if sys.platform == "win32":
        return
    for option, name, occupied in (
        ("--vtk", "reserved.vtk", "reserved.vtk"),
        ("--vtk-series", "reserved-index.pvd", "reserved-index.pvd"),
        ("--vtk-series", "reserved-frame.pvd", "reserved-frame_000001.vtk"),
        ("--energy-csv", "reserved.csv", "reserved.csv"),
    ):
        prior = directory / occupied
        missing = directory / "missing-target"
        prior.symlink_to(missing)
        invoke(exe, mesh, *args, option, directory / name, good=False)
        assert prior.is_symlink() and prior.readlink() == missing
        assert not missing.exists()
        if name != occupied:
            assert not (directory / name).exists()
            assert not (directory / "reserved-frame_000000.vtk").exists()
        assert not list(directory.glob("reserved*.tmp.*"))


def verify_energy_csv(exe, mesh, args, target):
    report = invoke(exe, mesh, *args, "--energy-csv", target)
    assert "Energy CSV" in report and "rows 5" in report
    expected = [
        "step", "time_s", "heat_content_J", "source_energy_J",
        "neumann_energy_J", "robin_energy_J",
        "dirichlet_energy_J", "balance_residual_J",
    ]
    with target.open("r", encoding="utf-8", newline="") as stream:
        reader = csv.DictReader(stream)
        assert reader.fieldnames == expected
        rows = list(reader)
    assert len(rows) == 5
    previous_content = 600.0
    for index, row in enumerate(rows, 1):
        assert int(row["step"]) == index
        values = {key: float(row[key]) for key in expected[1:]}
        assert all(map(math.isfinite, values.values()))
        assert math.isclose(values["time_s"], 0.1 * index,
                            rel_tol=0.0, abs_tol=1e-14)
        assert math.isclose(values["heat_content_J"], 600.0 + 0.4 * index,
                            rel_tol=0.0, abs_tol=1e-7)
        assert math.isclose(values["source_energy_J"], 0.4,
                            rel_tol=0.0, abs_tol=1e-9)
        for key in ("neumann_energy_J", "robin_energy_J", "dirichlet_energy_J"):
            assert abs(values[key]) < 1e-8
        assert abs(values["balance_residual_J"]) < 1e-7
        expected_content = previous_content + sum(
            values[key] for key in
            ("source_energy_J", "neumann_energy_J",
             "robin_energy_J", "dirichlet_energy_J")
        )
        assert abs(expected_content - values["heat_content_J"]) < 1e-7
        previous_content = values["heat_content_J"]

    # An output exists: a second run must fail without modifying it.
    original = target.read_bytes()
    invoke(exe, mesh, *args, "--energy-csv", target, good=False)
    assert target.read_bytes() == original
    invoke(exe, mesh, *args, "--energy-csv", target.with_suffix(".txt"), good=False)
    invoke(exe, mesh, *args, "--energy-csv", target.parent / "absent" / "energy.csv",
           good=False)




def verify_layer_specific_heating(exe, mesh, directory):
    # The reference wall has two 0.5 m³ layers. Insulating the exterior and
    # setting source/capacity = 3 K/s in each layer gives T(t) = 300 + 3t
    # everywhere, regardless of the unequal conductivities and capacities.
    common = ("--material", 11, 1, "--material", 22, 3,
              "--capacity", 11, 2, "--capacity", 22, 5,
              "--initial", 300, "--dt", 0.1, "--steps", 5)
    source_energy = 0.1 * 0.5 * (6 + 15)
    heat_capacity = 0.5 * (2 + 5)

    def run(scheme, rates, case):
        pvd, ledger = (directory / (case + suffix) for suffix in (".pvd", ".csv"))
        report = invoke(exe, mesh, *common, "--scheme", scheme,
                        "--heat-source", 11, rates[0], "--heat-source", 22, rates[1],
                        "--vtk-series", pvd, "--energy-csv", ledger)
        assert report_number(report, "max_abs_energy_balance_residual") < 1e-7
        with ledger.open("r", encoding="utf-8", newline="") as stream:
            rows = list(csv.DictReader(stream))
        assert len(rows) == 5
        frames = ET.parse(pvd).getroot().findall("./Collection/DataSet")
        assert len(frames) == 6
        max_temp_error = 0.0
        max_energy_error = 0.0
        for step, frame in enumerate(frames):
            time = 0.1 * step
            assert math.isclose(float(frame.attrib["timestep"]), time, abs_tol=1e-14, rel_tol=0)
            values = temperatures(directory / frame.attrib["file"])
            assert len(values) == 12
            max_temp_error = max(max_temp_error,
                                 max(abs(value - (300 + 3 * time)) for value in values))
            if step:
                row = rows[step - 1]
                assert int(row["step"]) == step
                assert abs(float(row["time_s"]) - time) < 1e-14
                assert abs(float(row["source_energy_J"]) - source_energy) < 1e-9
                error = abs(float(row["heat_content_J"]) - heat_capacity * (300 + 3 * time))
                assert error < 1e-7
                max_energy_error = max(max_energy_error, error)
                for key in ("neumann_energy_J", "robin_energy_J", "dirichlet_energy_J"):
                    assert abs(float(row[key])) < 1e-8
        return max_temp_error, max_energy_error

    for scheme in ("be", "cn"):
        temp_error, energy_error = run(scheme, (6, 15), "layer-" + scheme)
        assert temp_error < 1e-7, (scheme, temp_error)
        # Swapping source tags leaves total heat input/content unchanged but
        # must break the spatial manufactured solution.
        swapped_error, _ = run(scheme, (15, 6), "swapped-" + scheme)
        assert swapped_error > 0.1, (scheme, swapped_error)
        print(f"Layer heating {scheme}: max temperature error {temp_error:.9g} K, "
              f"heat content error {energy_error:.9g} J, swapped-source error {swapped_error:.9g} K.")


def run_named_study(executable, mesh, args, vtk):
    return subprocess.run(
        [str(executable), str(mesh), *args, "--vtk", str(vtk)],
        capture_output=True, check=False, timeout=30,
    )


def verify_named_study(executable, root, mesh, extra):
    numeric = ["--material", "11", "1", "--material", "22", "3",
               "--temperature", "101", "400", "--temperature", "102", "300", *extra]
    named = ["--material", "Shared", "1", "--material", "Right material", "3",
             "--temperature", "Shared", "400", "--temperature", "Cold side", "300", *extra]
    normal, named_out, rejected = (root / (executable.stem + suffix)
                                   for suffix in ("-numeric.vtk", "-named.vtk", "-rejected.vtk"))
    base, named_result = (run_named_study(executable, mesh, args, out)
                          for args, out in ((numeric, normal), (named, named_out)))
    assert base.returncode == named_result.returncode == 0, (base, named_result)
    base_summary = [line for line in base.stdout.splitlines() if not line.startswith(b"VTK result ")]
    named_summary = [line for line in named_result.stdout.splitlines() if not line.startswith(b"VTK result ")]
    assert base_summary and base_summary == named_summary
    assert normal.read_bytes() == named_out.read_bytes()

    original = mesh.read_text(encoding="ascii")
    for name, old, replacement, opts, diagnostic in (
        ("volume", '3 22 "Right material"', '3 22 "Shared"',
         ["--material", "Shared", *numeric[2:]], b"dimension 3, tags 11 and 22"),
        ("surface", '2 102 "Cold side"', '2 102 "Shared"',
         [*numeric[:7], "Shared", *numeric[8:]], b"dimension 2, tags 101 and 102"),
    ):
        bad = root / (name + ".msh")
        assert original.count(old) == 1
        bad.write_text(original.replace(old, replacement), encoding="ascii")
        refusal = run_named_study(executable, bad, opts, rejected)
        assert refusal.returncode != 0 and not refusal.stdout, (name, refusal)
        assert b"Ambiguous Gmsh physical group name" in refusal.stderr, refusal
        assert diagnostic in refusal.stderr, refusal
        assert not rejected.exists()


def verify_physical_names(executable, source, root):
    mesh = root / "named wall.msh"
    names = ('$PhysicalNames\n4\n3 11 "Shared"\n3 22 "Right material"\n'
             '2 101 "Shared"\n2 102 "Cold side"\n$EndPhysicalNames\n')
    mesh.write_text(source.read_text(encoding="ascii").replace(
        "$Nodes\n", names + "$Nodes\n", 1), encoding="ascii")
    verify_named_study(executable, root, mesh, [
        "--capacity", "11", "2", "--capacity", "22", "5",
        "--initial", "350", "--dt", ".1", "--steps", "2",
    ])


def verify_boundary_limited_equilibrium(exe, mesh, directory):
    # Series resistance of two 0.5 m layers is 2/3 m² K/W. Anchored at 350 K
    # with 12 W/m² outward on the opposite face, the exact temperatures at
    # x=0, 0.5, 1 m are 350, 344, 342 K. A film h=4, T_inf=339 gives the
    # same outward flux. Reverse prescribed flux inverts the gradient.
    dt, steps = 0.5, 200
    common = ("--material", 11, 1, "--material", 22, 3,
              "--capacity", 11, 2, "--capacity", 22, 5,
              "--initial", 350, "--temperature", 101, 350,
              "--dt", dt, "--steps", steps, "--scheme", "be")
    for name, boundary, direction, energy_key in (
        ("outward", ("--flux", 102, 12), 1, "neumann_energy_J"),
        ("inward", ("--flux", 102, -12), -1, "neumann_energy_J"),
        ("film", ("--convection", 102, 4, 339), 1, "robin_energy_J"),
    ):
        vtk = directory / (name + "-equilibrium.vtk")
        ledger = directory / (name + "-equilibrium.csv")
        report = invoke(exe, mesh, *common, *boundary, "--vtk", vtk, "--energy-csv", ledger)
        assert report_number(report, "final_time") == steps * dt
        assert report_number(report, "max_abs_energy_balance_residual") < 1e-7
        text = vtk.read_text(encoding="utf-8")
        points = re.search(r"POINTS\s+(\d+)\s+\w+\s+", text)
        assert points is not None and int(points[1]) == 12
        xyz = [float(x) for x in text[points.end():].split()[:36]]
        field = temperatures(vtk)
        assert len(field) == 12
        error = max(abs(t - (350 - direction *
                            (12 * min(x, 0.5) + 4 * max(x - 0.5, 0))))
                    for t, x in zip(field, xyz[::3]))
        assert error < 1e-7, (name, error)
        with ledger.open("r", encoding="utf-8", newline="") as stream:
            rows = list(csv.DictReader(stream))
        assert len(rows) == steps
        last = rows[-1]
        assert float(last["time_s"]) == steps * dt
        assert abs(float(last[energy_key]) + direction * 12 * dt) < 1e-7
        assert abs(float(last["dirichlet_energy_J"]) - direction * 12 * dt) < 1e-7
        assert abs(float(last["source_energy_J"])) < 1e-8
        unused = "robin_energy_J" if energy_key == "neumann_energy_J" else "neumann_energy_J"
        assert abs(float(last[unused])) < 1e-8
        print(f"Layered {name}: final max error {error:.9g} K, "
              f"boundary exchange {float(last[energy_key]):.9g} J.")


def verify_time_orders(exe, directory):
    # Unit tetrahedron. Only the apex is free: K44 = k/6 and the
    # consistent mass M44 = capacity/60, so lambda = K44/M44 = 1/s.
    mesh = directory / "one-free-node.msh"
    mesh.write_text("""$MeshFormat
2.2 0 8
$EndMeshFormat
$Nodes
4
1 0 0 0
2 1 0 0
3 0 1 0
4 0 0 1
$EndNodes
$Elements
2
1 2 2 101 101 1 3 2
2 4 2 11 11 1 2 3 4
$EndElements
""", encoding="ascii")
    exact = 300 + 20 * math.exp(-1)
    for scheme, minimum_order in (("be", .9), ("cn", 1.9)):
        errors = []
        for steps in (5, 10, 20):
            dt = 1 / steps
            vtk = directory / f"scalar-{scheme}-{steps}.vtk"
            ledger = vtk.with_suffix(".csv")
            report = invoke(
                exe, mesh, "--material", 11, .6, "--capacity", 11, 6,
                "--initial", 320, "--temperature", 101, 300,
                "--dt", dt, "--steps", steps, "--scheme", scheme, "--vtk", vtk, "--energy-csv", ledger,
            )
            assert abs(report_number(report, "final_time") - 1.) < 1e-12
            assert report_number(report, "max_abs_energy_balance_residual") < 1e-8
            values = temperatures(vtk)
            assert values[:3] == [300.] * 3 and len(values) == 4
            factor = (1 + dt)**-1 if scheme == "be" else (1 - dt/2)/(1 + dt/2)
            assert abs(values[3] - (300 + 20 * factor**steps)) < 1e-10
            # Integral of the apex shape function is V/4: its heat
            # content uses the mass row sum (1/4 J/K), not its diagonal.
            with ledger.open(encoding="utf-8", newline="") as stream:
                rows = list(csv.DictReader(stream))
            assert len(rows) == steps
            previous = 305.
            for i, row in enumerate(rows, 1):
                content = 300 + 5 * factor**i
                assert abs(float(row["heat_content_J"]) - content) < 1e-9
                assert abs(float(row["dirichlet_energy_J"]) - (content - previous)) < 1e-9
                assert float(row["dirichlet_energy_J"]) < 0
                assert all(abs(float(row[f"{term}_energy_J"])) < 1e-10
                           for term in ("source", "neumann", "robin"))
                previous = content
            error = abs(values[3] - exact)
            assert 0 < error < 1
            errors.append(error)
        orders = [math.log2(a/b) for a, b in zip(errors, errors[1:])]
        assert all(order > minimum_order for order in orders), (scheme, orders, errors)
        print(f"One-free-node time verification {scheme}: errors_K={errors}, orders={orders}")


def verify_transient_tensor_cross_terms(exe, directory):
    # Equal-volume sheared unit tetrahedron. The free apex shape function
    # is x+y+z, so all three off-diagonal entries affect the discrete ODE.
    mesh = directory / "one-free-node-oblique.msh"
    mesh.write_text("""$MeshFormat
2.2 0 8
$EndMeshFormat
$Nodes
4
1 0 0 0
2 1 0 -1
3 0 1 -1
4 0 0 1
$EndNodes
$Elements
2
1 2 2 101 101 1 3 2
2 4 2 11 11 1 2 3 4
$EndElements
""", encoding="ascii")
    # V=1/6, M44=20V/10=1/3 J/K, and source load at the apex is
    # 120V/4=5 W. The stiffness is 10/6 W/K with cross terms and
    # 9/6 W/K without. The global source adds 2 J each 0.1 s step.
    dt, steps = .1, 8
    for scheme, theta in (("be", 1.), ("cn", .5)):
        finals = []
        for label, off_diagonal, rate in (
            ("full", (.25, -.5, .75), 5.),
            ("diagonal", (0., 0., 0.), 4.5),
        ):
            vtk = directory / f"oblique-{scheme}-{label}.vtk"
            ledger = vtk.with_suffix(".csv")
            report = invoke(
                exe, mesh, "--material-tensor", 11, 2, 3, 4, *off_diagonal,
                "--capacity", 11, 20, "--heat-source", 11, 120,
                "--initial", 320, "--temperature", 101, 300,
                "--dt", dt, "--steps", steps, "--scheme", scheme,
                "--vtk", vtk, "--energy-csv", ledger,
            )
            assert report_number(report, "max_abs_energy_balance_residual") < 1e-8
            factor = (1 - (1-theta)*rate*dt)/(1 + theta*rate*dt)
            equilibrium = 15/rate
            with ledger.open(encoding="utf-8", newline="") as stream:
                rows = list(csv.DictReader(stream))
            assert len(rows) == steps
            previous = 1000 + (5/6)*20
            for i, row in enumerate(rows, 1):
                rise = equilibrium + (20-equilibrium)*factor**i
                content = 1000 + (5/6)*rise
                assert abs(float(row["heat_content_J"]) - content) < 1e-9
                assert abs(float(row["source_energy_J"]) - 2.) < 1e-9
                assert abs(float(row["dirichlet_energy_J"]) - (content-previous-2.)) < 1e-9
                assert all(abs(float(row[f"{term}_energy_J"])) < 1e-10
                           for term in ("neumann", "robin"))
                previous = content
            values = temperatures(vtk)
            assert len(values) == 4 and values[:3] == [300.] * 3
            assert abs(values[3] - (300 + rise)) < 1e-10
            finals.append(values[3])
        assert finals[1] - finals[0] > .45, (scheme, finals)
        print(f"Transient cross terms {scheme}: apex_K={finals}")


def verify_disconnected_insulated_bodies(exe, directory):
    # Equal unit tetrahedra with distinct physical tags and no shared
    # nodes or boundary exchange. Their heat loads cancel globally, so
    # checking total energy alone would miss a dropped or misplaced load.
    mesh = directory / "two-insulated-bodies.msh"
    mesh.write_text("""$MeshFormat
2.2 0 8
$EndMeshFormat
$Nodes
8
1 0 0 0
2 1 0 0
3 0 1 0
4 0 0 1
5 3 0 0
6 4 0 0
7 3 1 0
8 3 0 1
$EndNodes
$Elements
2
1 4 2 11 11 1 2 3 4
2 4 2 22 22 5 6 7 8
$EndElements
""", encoding="ascii")
    dt, steps = .125, 12
    for scheme in ("be", "cn"):
        pvd = directory / f"insulated-{scheme}.pvd"
        ledger = pvd.with_suffix(".csv")
        report = invoke(
            exe, mesh, "--material", 11, 1, "--material", 22, 3,
            "--capacity", 11, 20, "--capacity", 22, 40,
            "--heat-source", 11, 120, "--heat-source", 22, -120,
            "--initial", 300, "--dt", dt, "--steps", steps, "--scheme", scheme,
            "--vtk-series", pvd, "--energy-csv", ledger,
        )
        assert abs(report_number(report, "final_time") - steps * dt) < 1e-12
        assert report_number(report, "max_abs_energy_balance_residual") < 1e-8
        frames = ET.parse(pvd).getroot().findall("./Collection/DataSet")
        assert len(frames) == steps + 1
        max_nodal_error = 0.
        max_body_energy_error = 0.
        for i, frame in enumerate(frames):
            time = i * dt
            assert float(frame.attrib["timestep"]) == time
            values = temperatures(directory / frame.attrib["file"])
            assert len(values) == 8
            for body, (start, rate, capacity) in enumerate(((0, 6., 20.), (4, -3., 40.))):
                nodal = values[start:start + 4]
                error = max(abs(t - (300 + rate*time)) for t in nodal)
                max_nodal_error = max(max_nodal_error, error)
                assert error < 1e-9, (scheme, i, body, error)
                # The integral of linear P1 temperature on a tet equals
                # its four-node mean times the element volume of 1/6 m³.
                energy_change = capacity / 6 * (sum(nodal) / 4 - 300)
                energy_error = abs(energy_change - (20. if body == 0 else -20.) * time)
                max_body_energy_error = max(max_body_energy_error, energy_error)
                assert energy_error < 1e-8
        with ledger.open(encoding="utf-8", newline="") as stream:
            rows = list(csv.DictReader(stream))
        assert len(rows) == steps
        for row in rows:
            assert abs(float(row["heat_content_J"]) - 3000.) < 1e-8
            assert all(abs(float(row[f"{term}_energy_J"])) < 1e-9
                       for term in ("source", "neumann", "robin", "dirichlet"))
        print(f"Disconnected insulated bodies {scheme}: final_K={values[0], values[4]}, "
              f"max_error_K={max_nodal_error:.3g}, max_body_energy_error_J={max_body_energy_error:.3g}")


def main():
    exe, mesh = Path(sys.argv[1]).resolve(), Path(sys.argv[2]).resolve()
    with tempfile.TemporaryDirectory(prefix="toxal-gmsh-transient-") as temp:
        directory = Path(temp)
        args = ("--material", 11, 1, "--material", 22, 3,
                "--capacity", 11, 2, "--capacity", 22, 2,
                "--initial", 300, "--source", 4, "--dt", 0.1,
                "--steps", 5, "--scheme", "cn")
        pvd = directory / "uniform_heat.pvd"
        verify_energy_csv(exe, mesh, args, directory / "budget.csv")
        paired_series = directory / "budget_series.pvd"
        paired_csv = directory / "budget_series.csv"
        invoke(exe, mesh, *args, "--vtk-series", paired_series,
               "--energy-csv", paired_csv)
        assert paired_series.is_file() and paired_csv.is_file()
        verify_series(exe, mesh, args, pvd)
        verify_exclusive_publication(exe, mesh, args, directory)
        verify_time_orders(exe, directory)
        verify_transient_tensor_cross_terms(exe, directory)
        verify_disconnected_insulated_bodies(exe, directory)
        verify_layer_specific_heating(exe, mesh, directory)
        verify_boundary_limited_equilibrium(exe, mesh, directory)
        verify_physical_names(exe, mesh, directory)

        final_vtk = directory / "uniform_final.vtk"
        final_report = invoke(exe, mesh, *args, "--vtk", final_vtk)
        assert abs(report_number(final_report, "final_time") - 0.5) < 1e-12
        final_values = temperatures(final_vtk)
        assert max(abs(value - 301.0) for value in final_values) < 1e-7

        # No source and no boundary exchange preserve a uniform insulated field.
        equilibrium = invoke(
            exe, mesh, "--material", 11, 1, "--material", 22, 3,
            "--capacity", 11, 2, "--capacity", 22, 2,
            "--initial", 300, "--dt", 0.1, "--steps", 3
        )
        assert math.isclose(report_number(equilibrium, "min_temperature"),
                            300.0, abs_tol=1e-9)
        assert math.isclose(report_number(equilibrium, "max_temperature"),
                            300.0, abs_tol=1e-9)
        assert report_number(equilibrium, "max_abs_energy_balance_residual") < 1e-8

        # A cell-only source is additive and must increase total thermal energy.
        cell_source = invoke(
            exe, mesh, "--material", 11, 1, "--material", 22, 3,
            "--capacity", 11, 2, "--capacity", 22, 2,
            "--initial", 300, "--heat-source", 22, 4,
            "--dt", 0.1, "--steps", 5
        )
        assert report_number(cell_source, "max_temperature") > 300.0
        assert report_number(cell_source, "max_abs_energy_balance_residual") < 1e-7

        # Positive prescribed outward flux cools the tagged exterior face.
        neumann = invoke(
            exe, mesh, "--material", 11, 1, "--material", 22, 3,
            "--capacity", 11, 2, "--capacity", 22, 2,
            "--initial", 300, "--flux", 102, 2,
            "--dt", 0.05, "--steps", 3, "--scheme", "be"
        )
        assert report_number(neumann, "min_temperature") < 300.0
        report_number(neumann, "max_temperature")  # finite, even if the P1 mesh overshoots locally
        assert report_number(neumann, "max_abs_energy_balance_residual") < 1e-7

        # Mixed scalar/tensor materials, fixed temperature and convection.
        mixed = invoke(
            exe, mesh, "--material", 11, 1,
            "--material-tensor", 22, 3, 2, 1, 0, 0, 0,
            "--capacity", 11, 2, "--capacity", 22, 4,
            "--initial", 300, "--temperature", 101, 295,
            "--convection", 102, 10, 290,
            "--dt", 0.05, "--steps", 3, "--scheme", "be"
        )
        assert report_number(mixed, "min_temperature") >= 289.9
        assert report_number(mixed, "max_temperature") <= 300.1
        assert report_number(mixed, "max_abs_energy_balance_residual") < 1e-7

        # Missing material coverage, invalid data, tags, and output modes fail.
        invoke(exe, mesh, "--material", 11, 1,
               "--capacity", 11, 2, "--capacity", 22, 2,
               "--initial", 300, "--dt", 0.1, "--steps", 1, good=False)
        bad_capacity = (
            "--material", 11, 1, "--material", 22, 3,
            "--capacity", 11, -1, "--capacity", 22, 2,
            "--initial", 300, "--dt", 0.1, "--steps", 1,
        )
        invoke(exe, mesh, *bad_capacity, good=False)
        invoke(exe, mesh, *args, "--temperature", 999, 300, good=False)
        invoke(exe, mesh, *args, "--temperature", 101, 300,
               "--flux", 101, 1, good=False)
        bad_tensor = (
            "--material", 11, 1,
            "--material-tensor", 22, 1, 1, 1, 2, 0, 0,
            "--capacity", 11, 2, "--capacity", 22, 2,
            "--initial", 300, "--dt", 0.1, "--steps", 1,
        )
        invoke(exe, mesh, *bad_tensor, good=False)
        invoke(exe, mesh, "--check-mesh", "--energy-csv",
               directory / "mesh_budget.csv", good=False)
        invoke(exe, mesh, *args, "--energy-csv",
               directory / "dup.csv", "--energy-csv",
               directory / "dup2.csv", good=False)
        invoke(exe, mesh, *args, "--vtk", mesh, good=False)
        invoke(exe, mesh, *args, "--vtk-series",
               directory / "invalid.txt", good=False)
        invoke(exe, mesh, *args, "--vtk", directory / "both.vtk",
               "--vtk-series", directory / "both.pvd", good=False)

    print("PASS: Gmsh transient BE/CN, PVD frames, cell fields, source, flux, energy and invalid-input checks")


if __name__ == "__main__":
    if len(sys.argv) != 3:
        sys.exit("Usage: verify_gmsh_transient_heat_3d.py <executable> <mesh.msh>")
    main()
