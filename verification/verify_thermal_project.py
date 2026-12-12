"""Independent, standard-library checks of the installed toxal-run file protocol."""
import argparse
from itertools import combinations
import math
from pathlib import Path
import re
import subprocess
import tempfile


def require(condition, message):
    if not condition:
        raise AssertionError(message)


def near(actual, reference, tolerance, description):
    require(math.isfinite(actual) and abs(actual - reference) <= tolerance,
            f"{description}: {actual:.12g}, reference {reference:.12g}, tolerance {tolerance:g}")


def invoke(runner, *args, success=True):
    cmd = [str(runner), *map(str, args)]
    result = subprocess.run(cmd, capture_output=True, text=True, timeout=90)
    if success:
        require(result.returncode == 0, f"{cmd}: {result.stderr}")
    else:
        require(result.returncode > 0 and result.stderr and not result.stdout,
                f"Unexpected failure response: {result}")
    return result.stdout


def read_vtk(path):
    tokens = path.read_text(encoding="ascii").split()

    def numbers(key, offset, width, count, cast=float):
        i = tokens.index(key) + offset
        return [tuple(map(cast, tokens[j:j + width])) for j in range(i, i + count * width, width)]

    count = int(tokens[tokens.index("POINTS") + 1])
    cells = int(tokens[tokens.index("CELLS") + 1])
    points = numbers("POINTS", 3, 3, count)
    connectivity = numbers("CELLS", 3, 5, cells, int)
    require(all(c[0] == 4 and len(set(c[1:])) == 4 and all(0 <= n < count for n in c[1:])
                for c in connectivity), "Invalid tetrahedron in exported mesh")
    require(int(tokens[tokens.index("POINT_DATA") + 1]) == count, "VTK point count")
    require(int(tokens[tokens.index("CELL_DATA") + 1]) == cells, "VTK cell count")
    temperatures = [x[0] for x in numbers("temperature", 5, 1, count)]
    fluxes = numbers("heat_flux", 2, 3, cells)
    return points, [c[1:] for c in connectivity], temperatures, fluxes


def solve(runner, project, vtk):
    text = invoke(runner, "solve", project, "--vtk", vtk)
    lines = text.splitlines()
    require(lines[0] == "TOXAL_RESULT 1", "Unknown result protocol")
    fields = dict(line.split() for line in lines[1:])
    data = read_vtk(vtk)
    require(len(data[0]) == int(fields["nodes"]) and len(data[1]) == int(fields["tetrahedra"]),
            "Process summary and VTK disagree")
    return {k: float(v) for k, v in fields.items() if k not in {"project", "study"}}, data


def tetrahedron_volume(points, cell):
    """Geometric volume of a linear tetrahedron, independent of node winding."""
    p0, p1, p2, p3 = (points[i] for i in cell)
    a = tuple(p1[j] - p0[j] for j in range(3))
    b = tuple(p2[j] - p0[j] for j in range(3))
    c = tuple(p3[j] - p0[j] for j in range(3))
    determinant = (
        a[0] * (b[1] * c[2] - b[2] * c[1])
        - a[1] * (b[0] * c[2] - b[2] * c[0])
        + a[2] * (b[0] * c[1] - b[1] * c[0])
    )
    volume = abs(determinant) / 6.0
    require(math.isfinite(volume) and volume > 0.0, "Invalid tetrahedron volume in exported VTK")
    return volume


def wall(runner, fixture, work):
    # Thermal resistances per unit area in series. No TOXAL or FEM computation.
    k, length, area, h, hot, ambient = 2.0, 0.5, 0.25, 12.0, 400.0, 300.0
    q = (hot - ambient) / (length / k + 1 / h)
    rate = area * q
    metrics, (points, _, temperature, fluxes) = solve(runner, fixture, work / "wall.vtk")
    error = max(abs(t - (hot - q * x / k)) for (x, _, _), t in zip(points, temperature))
    flux_error = max(math.dist(f, (q, 0, 0)) for f in fluxes)
    near(error, 0, 2e-8, "Maximum nodal field error [K]")
    near(flux_error, 0, 1e-6, "Maximum Fourier flux vector error [W/m^2]")
    near(metrics["convection_out_W"], rate, 2e-8, "Convective power [W]")
    near(metrics["fixed_out_W"], -rate, 2e-8, "Hot face reaction [W]")
    near(metrics["balance_defect_W"], 0, 2e-8, "Global balance [W]")
    near(metrics["min_K"], ambient + q / h, 2e-8, "Cold face [K]")
    print(f"wall: nodes={len(points)}, cold_K={metrics['min_K']:.14g}, convection_W={metrics['convection_out_W']:.14g}, "
          f"max_error_K={error:.6g}, max_flux_error_W_m2={flux_error:.6g}, balance_W={metrics['balance_defect_W']:.6g}")


def check_tensor_wall(runner, project, vtk, axis, flux, length, area):
    metrics, (points, cells, temperature, fluxes) = solve(runner, project, vtk)
    require(len(points) == 42 and len(cells) == 72, "Anisotropic wall mesh dimensions")
    temperature_error = max(abs(value - (400 - 150 * point[axis]))
                            for point, value in zip(points, temperature))
    flux_error = max(math.dist(vector, flux) for vector in fluxes)
    near(temperature_error, 0, 2e-8, "Anisotropic exact nodal temperature field [K]")
    near(flux_error, 0, 2e-8, "Anisotropic full Fourier heat-flux vector [W/m^2]")
    near(metrics["min_K"], 400 - 150 * length, 2e-8, "Minimum temperature [K]")
    near(metrics["max_K"], 400, 2e-8, "Maximum temperature [K]")
    rate = area * flux[axis]
    near(metrics["generated_W"], 0, 2e-8, "Heat generation [W]")
    near(metrics["neumann_out_W"], 0, 2e-8, "Net lateral power [W]")
    near(metrics["convection_out_W"], rate, 2e-8, "Robin power [W]")
    near(metrics["fixed_out_W"], -rate, 2e-8, "Fixed-temperature reaction [W]")
    near(metrics["balance_defect_W"], 0, 2e-8, "Global heat balance [W]")
    print(f"anisotropic axis={'xyz'[axis]} nodes={len(points)} tets={len(cells)} "
          f"T_max_error_K={temperature_error:.6g} q_max_error_W_m2={flux_error:.6g} "
          f"robin_W={metrics['convection_out_W']:.12g} balance_W={metrics['balance_defect_W']:.6g}")


def anisotropic(runner, fixture, work):
    # Each exact temperature gradient selects a different column of the same
    # conductivity tensor. Reference fluxes were calculated independently.
    lengths = (0.5, 0.25, 0.125)
    flux_vectors = ((300.0, 37.5, -22.5), (37.5, 450.0, 15.0), (-22.5, 15.0, 600.0))
    model, boundary, _ = fixture.read_text(encoding="ascii").partition("boundary ")
    require(boundary, "Expected boundary records in the distributed wall project")
    for axis, flux in enumerate(flux_vectors):
        project = fixture
        if axis != 0:
            # Keep the distributed geometry, mesh, material and solver records.
            # Replace the six face data for the y- or z-directed gradient.
            faces = []
            for index, name in enumerate("xyz"):
                if index == axis:
                    ambient = 400 - 150 * lengths[axis] - flux[axis] / 12
                    lower, upper = "temperature 400", f"convection 12 {ambient}"
                else:
                    lower, upper = f"outward_flux {-flux[index]}", f"outward_flux {flux[index]}"
                faces.extend((f"boundary steady wall {name}min {lower}",
                              f"boundary steady wall {name}max {upper}"))
            project = work / f"anisotropic-{'xyz'[axis]}.toxal"
            project.write_text(model + "\n".join([*faces, "end", ""]), encoding="ascii")
        area = math.prod(length for i, length in enumerate(lengths) if i != axis)
        check_tensor_wall(runner, project, work / "anisotropic.vtk", axis, flux, lengths[axis], area)


def integrate_two_film_caps(points, cells, temperatures, axis, length, n, area):
    # Exact integral of a P1 temperature over each planar triangle. An
    # unweighted average of all boundary vertices is not a surface integral.
    tangents = [i for i in range(3) if i != axis]
    u, v = tangents
    faces = ({}, {})
    for cell in cells:
        for side, plane in enumerate((0.0, length)):
            cap = [i for i in cell if points[i][axis] == plane]
            for face in combinations(cap, 3):
                a, b, c = (points[i] for i in face)
                measure = abs((b[u] - a[u]) * (c[v] - a[v])
                              - (b[v] - a[v]) * (c[u] - a[u])) / 2
                key = tuple(sorted(face))
                require(measure > 0 and key not in faces[side],
                        "Degenerate or repeated film boundary triangle")
                mean = math.fsum(temperatures[i] for i in face) / 3
                faces[side][key] = (measure, mean * measure)
    integrals = []
    for face in faces:
        require(len(face) == 2*n*n, "Incomplete film boundary triangulation")
        near(math.fsum(a for a, _ in face.values()), area, 2e-12, "Film face area [m^2]")
        integrals.append(math.fsum(t for _, t in face.values()))
    return integrals


def check_film_quadrature():
    # In the unit box, vertex 1 touches just one of the two bottom
    # triangles, each of area 1/2. Its piecewise linear contribution
    # is 1/6, not the arithmetic average 1/4 across the four vertices.
    points = tuple((x, y, z) for z in (0, 1) for y in (0, 1) for x in (0, 1))
    cells = ((0, 1, 3, 7), (0, 1, 5, 7), (0, 2, 3, 7),
             (0, 2, 6, 7), (0, 4, 5, 7), (0, 4, 6, 7))
    low, high = integrate_two_film_caps(
        points, cells, (0, 1, 0, 0, 0, 0, 0, 0), 2, 1, 1, 1)
    near(low, 1/6, 1e-15, "Nonuniform bottom-face P1 integral")
    near(high, 0, 1e-15, "Zero top-face P1 integral")


def two_film(runner, fixture, work, *, large=False):
    check_film_quadrature()
    # No prescribed-temperature face: two unequal films anchor each exact affine
    # solution. The lateral faces carry the off-diagonal Fourier components.
    lengths = (0.5, 0.25, 0.125)
    columns = ((2., .25, -.15), (.25, 3., .10), (-.15, .10, 4.))
    h_in, h_out, hot, cold = 7., 19., 415., 285.
    model, boundary, _ = fixture.read_text(encoding="ascii").partition("boundary ")
    require(boundary, "Expected boundary records in the distributed wall project")
    if large:
        # On the 32^3 x-axis case both preconditioners hit the cap at 1e-13.
        # Run this opt-in scale case at 1e-11 without changing the native
        # defaults or any independent temperature, flux or energy gate.
        template = "solver steady cg jacobi 2000 1e-13 1e-14"
        require(template in model, "Expected the distributed two-film solver settings")
        model = model.replace(template, "solver steady cg ic0 2000 1e-11 1e-14")
    for axis, column in enumerate(columns):
        length, k = lengths[axis], column[axis]
        normal_flux = (hot - cold) / (1 / h_in + length / k + 1 / h_out)
        surface_hot = hot - normal_flux / h_in
        flux = tuple(c * normal_flux / k for c in column)
        faces = []
        for index, name in enumerate("xyz"):
            if index == axis:
                lower, upper = f"convection {h_in} {hot}", f"convection {h_out} {cold}"
            else:
                lower, upper = f"outward_flux {-flux[index]:.17g}", f"outward_flux {flux[index]:.17g}"
            faces.extend((f"boundary steady wall {name}min {lower}",
                          f"boundary steady wall {name}max {upper}"))
        project = work / "two-film.toxal"
        vtk = work / "two-film.vtk"
        for n in ((8, 16, 32) if large else (2, 4)):
            model_n = model.replace("structured_tet 6 2 1", f"structured_tet {n} {n} {n}")
            require(model_n != model, "Expected template mesh")
            project.write_text(model_n + "\n".join([*faces, "end", ""]), encoding="ascii")
            metrics, (points, cells, temperatures, fluxes) = solve(runner, project, vtk)
            require(len(points) == (n + 1) ** 3 and len(cells) == 6 * n ** 3, "Unexpected structured mesh")
            error_t = max(abs(t - (surface_hot - normal_flux / k * p[axis]))
                          for p, t in zip(points, temperatures))
            error_f = max(math.dist(actual, flux) for actual in fluxes)
            # Reconstruct each film's power from the exported surface temperatures;
            # aggregate balance alone cannot distinguish a zero-transfer result.
            area = math.prod(d for i, d in enumerate(lengths) if i != axis)
            low, high = integrate_two_film_caps(points, cells, temperatures, axis, length, n, area)
            rate_in = h_in * (area * hot - low)
            rate_out = h_out * (high - area * cold)
            near(error_t, 0, 2e-8, "Dual-Robin temperature [K]")
            near(error_f, 0, 2e-7, "Dual-Robin full Fourier flux [W/m^2]")
            near(rate_in, area * normal_flux, 2e-8, "Inward film power [W]")
            near(rate_out, area * normal_flux, 2e-8, "Outward film power [W]")
            for field in ("convection_out_W", "fixed_out_W", "neumann_out_W", "balance_defect_W"):
                near(metrics[field], 0, 2e-8, f"Signed net {field}")
            print(f"two-film axis={'xyz'[axis]} n={n} nodes={len(points)} tets={len(cells)} "
                  f"max_T_error_K={error_t:.6g} max_q_error_W_m2={error_f:.6g} "
                  f"in_W={rate_in:.9g} out_W={rate_out:.9g}")
        # Deliberately remove the balanced pairwise lateral loads, without
        # changing the material, mesh or films. Net balance can still pass.
        insulated = [
            face.split("outward_flux ", 1)[0] + "outward_flux 0"
            if "outward_flux " in face else face
            for face in faces
        ]
        control = work / "two-film-missing-lateral-flux.toxal"
        control.write_text(model_n + "\n".join([*insulated, "end", ""]), encoding="ascii")
        residuals, (control_points, control_cells, temperatures, fluxes) = solve(
            runner, control, work / "two-film-missing-lateral-flux.vtk"
        )
        require((control_points, control_cells) == (points, cells),
                "Negative control changed the reference mesh")
        control_t = max(abs(t - (surface_hot - normal_flux / k * p[axis]))
                        for p, t in zip(points, temperatures))
        control_f = max(math.dist(actual, flux) for actual in fluxes)
        near(residuals["balance_defect_W"], 0, 2e-8, "Negative control global energy balance [W]")
        require(control_t > 0.01 and control_f > 1.,
                "Dual-Robin oracle failed to distinguish the missing lateral heat flux")
        print(f"two-film negative axis={'xyz'[axis]} tets={6 * n ** 3} "
              f"max_T_difference_K={control_t:.6g} max_q_difference_W_m2={control_f:.6g} "
              f"balance_defect_W={residuals['balance_defect_W']:.6g}")


def heated_films(runner, _fixture, work):
    # A rectangular solid with insulated sides and two distinct convective
    # caps, with no imposed temperatures. Derive powers from the continuous
    # solution, not from the discrete solver's aggregate energy report.
    length, area, conductivity, source = .5, .25 * .125, 2., 128.
    def exact_t(x):
        return 330 + 4*x - 32*x*x

    def exact_q(x):
        return -8 + 128*x

    films = ((4., 328.), (8., 317.))
    reference_powers = (-exact_q(0) * area, exact_q(length) * area)
    path, vtk = work / "heated-films.toxal", work / "heated-films.vtk"

    def run(n, boundary_films):
        path.write_text(f"""TOXAL_PROJECT 1
project film-reference
geometry sample box {length} 0.25 0.125
mesh grid sample structured_tet {n} {n} {n}
material solid isotropic {conductivity}
study steady steady_heat grid solid
source steady {source}
solver steady cg ic0 2000 1e-12 1e-14
boundary steady sample xmin convection {boundary_films[0][0]} {boundary_films[0][1]}
boundary steady sample xmax convection {boundary_films[1][0]} {boundary_films[1][1]}
end
""", encoding="ascii")
        metrics, (points, cells, temperatures, fluxes) = solve(runner, path, vtk)
        low, high = integrate_two_film_caps(points, cells, temperatures, 0, length, n, area)
        powers = tuple(h * (integral - ambient * area)
                       for (h, ambient), integral in zip(boundary_films, (low, high)))
        expected_generation = source * area * length
        near(metrics["generated_W"], expected_generation, 2e-8, "Volumetric heat [W]")
        near(metrics["convection_out_W"], expected_generation, 2e-8, "Net film power [W]")
        near(math.fsum(powers), expected_generation, 2e-8, "Integrated cap power [W]")
        near(metrics["balance_defect_W"], 0, 2e-8, "Heat balance [W]")
        near(metrics["fixed_out_W"], 0, 2e-8, "No fixed-temperature reactions [W]")
        return metrics, points, cells, temperatures, fluxes, powers

    previous = None
    for n in (4, 8, 16):
        metrics, points, cells, temperatures, fluxes, powers = run(n, films)
        require(len(points) == (n+1)**3 and len(cells) == 6*n**3, "Unexpected film mesh")
        e_t, e_q = [], []
        for cell, flux in zip(cells, fluxes):
            x = math.fsum(points[i][0] for i in cell) / 4
            e_t.append((math.fsum(temperatures[i] for i in cell) / 4 - exact_t(x))**2)
            e_q.append(math.dist(flux, (exact_q(x), 0., 0.))**2)
        errors = tuple(math.sqrt(math.fsum(e) / len(cells)) for e in (e_t, e_q))
        print(f"n={n} tets={len(cells)} T_rms={errors[0]:.9g} K q_rms={errors[1]:.9g} W/m2 "
              f"film_powers={powers} W balance={metrics['balance_defect_W']:.9g} W")
        if previous is not None:
            orders = [math.log2(a/b) for a, b in zip(previous, errors)]
            require(orders[0] > 1.6 and orders[1] > .8, f"Refinement orders {orders}")
            print(f"refinement orders T={orders[0]:.5f} q={orders[1]:.5f}")
        previous = errors
    for actual, reference in zip(powers, reference_powers):
        near(actual, reference, 2e-8, "Individual analytical film power [W]")

    # Swapping films is a genuinely different, also balanced case. An
    # aggregate-only test cannot distinguish it from the intended model.
    _, _, _, _, _, swapped = run(16, films[::-1])
    for actual, reference in zip(swapped, reference_powers[::-1]):
        near(actual, reference, 2e-8, "Swapped analytical film power [W]")
    require(abs(swapped[0] - powers[0]) > 1.4, "Swapping films did not change the first cap power")
    print(f"swapped film_powers={swapped} W; analytical original={reference_powers} W")


def generated(runner, fixture, work):
    # -kT''=Q, T(0)=400 and -kT'(L)=g. The box has insulated lateral faces.
    length, k, source, g = 0.5, 2.0, 240.0, 40.0
    base = fixture.read_text(encoding="ascii").replace("source steady 0", "source steady 240").replace(
        "convection 12 300", "outward_flux 40")
    previous = None
    for n in (2, 4, 8, 16):
        path = work / "generation.toxal"
        path.write_text(base.replace("8 3 2", f"{n} {n} {n}"), encoding="ascii")
        metrics, (points, cells, temperature, fluxes) = solve(runner, path, work / "generation.vtk")
        t_sq, q_sq = [], []
        for cell, flux in zip(cells, fluxes):
            x = sum(points[node][0] for node in cell) / 4
            computed = sum(temperature[node] for node in cell) / 4
            reference = 400 + ((source * length - g) * x - source * x * x / 2) / k
            t_sq.append((computed - reference) ** 2)
            q_sq.append(math.dist(flux, (g - source * (length - x), 0, 0)) ** 2)
        t_rms = math.sqrt(math.fsum(t_sq) / len(cells))
        q_rms = math.sqrt(math.fsum(q_sq) / len(cells))
        near(metrics["generated_W"], source * length**3, 2e-8, "Total generation [W]")
        near(metrics["neumann_out_W"], g * length**2, 2e-8, "Prescribed outward power [W]")
        near(metrics["fixed_out_W"], source * length**3 - g * length**2, 2e-8, "Reaction [W]")
        near(metrics["balance_defect_W"], 0, 2e-8, "Heat balance [W]")
        print(f"n={n} nodes={len(points)} tets={len(cells)} T_centroid_rms_K={t_rms:.8g} "
              f"q_centroid_rms_W_m2={q_rms:.8g} balance_W={metrics['balance_defect_W']:.6g}")
        if previous:
            t_order, q_order = math.log2(previous[0] / t_rms), math.log2(previous[1] / q_rms)
            require(t_order > 1.6 and q_order > 0.8, f"Refinement orders {t_order}, {q_order}")
            print(f"orders T={t_order:.5f} q={q_order:.5f}")
        previous = t_rms, q_rms


def cube_mean_reference(length, k, source, cutoff=127):
    """Positive volume-mean sine series; upper bound includes every omitted mode."""
    odd = range(1, cutoff + 1, 2)
    terms = (1.0 / (a*a * b*b * c*c * (a*a + b*b + c*c)) for a in odd for b in odd for c in odd)
    scale = source * length**2 / k
    lower = 512 * scale * math.fsum(terms) / math.pi**8
    tail = 8 * scale / (math.pi**4 * cutoff**3)
    return lower, lower + tail


def cube_fd_reference(n, length, k, source):
    """Independent SciPy implementation of the structured P1 mesh's seven-point nodal stencil."""
    import numpy as np
    from scipy.fft import dstn, idstn

    require(n % 2 == 0, "The center probe requires an even FD subdivision count")
    h = length / n
    mode = np.arange(1, n, dtype=float)
    axis = 4 * np.sin(np.pi * mode / (2 * n))**2 / h**2
    eigenvalues = axis[:, None, None] + axis[None, :, None] + axis[None, None, :]
    rhs = np.full((n - 1, n - 1, n - 1), source / k)
    rise = idstn(dstn(rhs, type=1, norm="ortho") / eigenvalues, type=1, norm="ortho")
    # All boundary rises are zero in the tensor-product trapezoidal integral.
    mean_rise = float(np.sum(rise, dtype=float) / n**3)
    center_rise = float(rise[n // 2 - 1, n // 2 - 1, n // 2 - 1])
    return mean_rise, center_rise, rise


def cube_cell_fv_mean(n, length, k, source):
    """Independent cell-centred finite-volume solve using SciPy's orthonormal DST-II."""
    import numpy as np
    from scipy.fft import dstn, idstn

    h = length / n
    mode = np.arange(1, n + 1, dtype=float)
    axis = 4 * np.sin(np.pi * mode / (2 * n))**2 / h**2
    eigenvalues = axis[:, None, None] + axis[None, :, None] + axis[None, None, :]
    rhs = np.full((n, n, n), source / k)
    # Half-cell Dirichlet distances give boundary diagonal 3 and interior diagonal 2.
    rise = idstn(
        dstn(rhs, type=2, norm="ortho") / eigenvalues,
        type=2, norm="ortho"
    )
    return float(np.mean(rise, dtype=float))


def cube(runner, fixture, work, check_scipy=False):
    length, k, source, boundary = 0.5, 2.0, 240.0, 300.0
    lower, upper = cube_mean_reference(length, k, source)
    print(f"Continuum mean rise bracket [{lower:.12g}, {upper:.12g}] K")
    base = fixture.read_text(encoding="ascii")
    mesh_record = "structured_tet 16 16 16"
    require(base.count(mesh_record) == 1, "Expected one 16-subdivision cube mesh record")
    previous_errors = None
    for n in (4, 8, 16):
        path = work / "cube.toxal"
        path.write_text(base.replace(mesh_record, f"structured_tet {n} {n} {n}"), encoding="ascii")
        metrics, (points, cells, temperature, _) = solve(runner, path, work / "cube.vtk")
        boundary_error = max(abs(t - boundary) for point, t in zip(points, temperature)
                             if any(x in (0, length) for x in point))
        near(boundary_error, 0, 2e-8, "All fixed boundary nodes [K]")

        # The structured mesh is invariant under inversion through the cube center.
        # Check every nodal value against its geometrically reflected counterpart.
        point_index = {tuple(round(x, 12) for x in point): i for i, point in enumerate(points)}
        require(len(point_index) == len(points), "Cube mesh contains duplicate rounded coordinates")
        symmetry_error = 0.0
        for i, point in enumerate(points):
            reflected = tuple(round(length - x, 12) for x in point)
            partner = point_index.get(reflected)
            require(partner is not None, f"Missing reflected cube node for {point}")
            symmetry_error = max(symmetry_error, abs(temperature[i] - temperature[partner]))
        near(symmetry_error, 0, 2e-8, "Inversion symmetry of nodal temperature [K]")

        center_nodes = [i for i, point in enumerate(points)
                        if all(abs(x - length / 2) <= 1e-12 for x in point)]
        require(len(center_nodes) == 1, "Expected exactly one cube-center node")
        center_rise = temperature[center_nodes[0]] - boundary
        near(temperature[center_nodes[0]], max(temperature), 2e-8,
             "Maximum nodal temperature must occur at the cube center [K]")
        near(metrics["max_K"], temperature[center_nodes[0]], 2e-8,
             "Reported peak temperature must match the center probe [K]")

        # A linear P1 field integrates exactly as the mean of its four vertices.
        # Weight each element by its geometric volume; do not assume equal cells.
        volumes, weighted_rises = [], []
        for cell in cells:
            volume = tetrahedron_volume(points, cell)
            volumes.append(volume)
            weighted_rises.append(
                volume * math.fsum(temperature[i] - boundary for i in cell) / 4
            )
        total_volume = math.fsum(volumes)
        near(total_volume, length**3, 2e-12, "Exported tetrahedral cube volume [m^3]")
        mean_rise = math.fsum(weighted_rises) / total_volume
        errors = (lower - mean_rise, upper - mean_rise)
        require(errors[0] > 0, f"Expected refinement from below, observed {mean_rise:g} K")
        near(metrics["generated_W"], source * length**3, 2e-8, "Cube heat generation [W]")
        near(metrics["fixed_out_W"], source * length**3, 2e-8, "Six-face outward reaction [W]")
        near(metrics["balance_defect_W"], 0, 2e-8, "Cube heat balance [W]")
        print(f"cube n={n} mean_rise_K={mean_rise:.12g} center_rise_K={center_rise:.12g} "
              f"volume_m3={total_volume:.12g} symmetry_error_K={symmetry_error:.3g} "
              f"error_upper_K={errors[1]:.8g} "
              f"fixed_out_W={metrics['fixed_out_W']:.12g} balance_W={metrics['balance_defect_W']:.6g}")
        if previous_errors:
            # Worst-case order over both continuum error intervals.
            order_lower = math.log2(previous_errors[0] / errors[1])
            require(order_lower > 1.65, f"Cube mean convergence order lower bound {order_lower}")
            print(f"mean_order_lower={order_lower:.7g}")
        previous_errors = errors
    require(errors[1] < 0.025, "Finest cube mean exceeds its 0.025 K error allowance")
    if check_scipy:
        previous_mean = None
        previous_center = None
        previous_center_difference = None
        for n in (16, 32, 64):
            fd_mean, fd_center, fd_rise = cube_fd_reference(n, length, k, source)
            require(fd_mean < lower, "FD cube reference exceeds continuum bracket")
            if previous_mean is not None:
                require(math.log2((lower - previous_mean) / (upper - fd_mean)) > 1.8,
                        "FD cube mean refinement")
            if previous_center is not None:
                center_difference = abs(previous_center - fd_center)
                if previous_center_difference is not None:
                    center_order = math.log2(previous_center_difference / center_difference)
                    require(center_order > 1.8, f"FD cube center refinement order {center_order}")
                    print(f"center_refinement_order={center_order:.7g}")
                previous_center_difference = center_difference
            if n == 16:
                near(fd_mean, mean_rise, 0.025, "Independent FD and FEM mean temperature [K]")
                near(fd_center, center_rise, 0.025,
                     "Independent FD and FEM center temperature rise [K]")

                # Compare every exported P1 node with the independent spectral FD field.
                # The six-face Dirichlet boundary is zero rise in both formulations.
                require(len(points) == (n + 1)**3, "Expected a complete Cartesian cube node grid")
                grid_nodes = set()
                nodal_errors = []
                h = length / n
                for point, actual in zip(points, temperature):
                    ijk = tuple(round(coordinate / h) for coordinate in point)
                    require(all(0 <= index <= n for index in ijk),
                            f"TOXAL node lies outside the independent FD grid: {point}")
                    for coordinate, index in zip(point, ijk):
                        near(coordinate, index * h, 2e-12,
                             "TOXAL node must coincide with an independent FD grid point [m]")
                    require(ijk not in grid_nodes, f"Duplicate independent FD grid node {ijk}")
                    grid_nodes.add(ijk)
                    if any(index in (0, n) for index in ijk):
                        expected = boundary
                    else:
                        expected = boundary + float(fd_rise[ijk[0] - 1, ijk[1] - 1, ijk[2] - 1])
                    nodal_errors.append(actual - expected)
                require(len(grid_nodes) == (n + 1)**3, "Independent FD comparison missed cube nodes")
                maximum_nodal_error = max(abs(error) for error in nodal_errors)
                rms_nodal_error = math.sqrt(math.fsum(error * error for error in nodal_errors) /
                                            len(nodal_errors))
                near(maximum_nodal_error, 0, 2e-8,
                     "Maximum full-field TOXAL/SciPy nodal temperature difference [K]")
                near(rms_nodal_error, 0, 2e-8,
                     "RMS full-field TOXAL/SciPy nodal temperature difference [K]")
                print(f"full_field_nodes={len(nodal_errors)} max_error_K={maximum_nodal_error:.6g} "
                      f"rms_error_K={rms_nodal_error:.6g}")
            print(f"SciPy FD n={n} mean_rise_K={fd_mean:.12g} center_rise_K={fd_center:.12g} "
                  f"error_upper_K={upper-fd_mean:.8g}")
            previous_mean = fd_mean
            previous_center = fd_center
        require(upper - previous_mean < 0.002, "Finest FD mean exceeds its 0.002 K allowance")

        # A cell-centred finite-volume grid has a different spatial discretization
        # from TOXAL's vertex-based P1 tetrahedra; it approaches the continuum from above.
        previous_error_lower = None
        for n in (16, 32, 64):
            fv_mean = cube_cell_fv_mean(n, length, k, source)
            require(fv_mean > upper, "Cell-centred FV mean must approach the continuum from above")
            error_lower = fv_mean - upper
            error_upper = fv_mean - lower
            if previous_error_lower is not None:
                order_lower = math.log2(previous_error_lower / error_upper)
                require(order_lower > 1.8, f"Independent cell-FV refinement order {order_lower}")
                print(f"cell_fv_order_lower={order_lower:.7g}")
            print(f"SciPy cell-FV n={n} mean_rise_K={fv_mean:.12g} error_upper_K={error_upper:.8g}")
            previous_error_lower = error_lower
        require(error_upper < 0.002,
                "Finest independent cell-centred FV mean exceeds its 0.002 K allowance")


def persistence(runner, fixture, work):
    src, dst = work / "input.toxal", work / "saved model.toxal"
    vtk = work / "result.vtk"
    base = fixture.read_text(encoding="ascii")
    src.write_bytes(base.replace("\n", "\r\n").encode("ascii"))
    invoke(runner, "save-as", src, dst)
    canonical = dst.read_bytes()
    invoke(runner, "save-as", dst, dst)
    require(dst.read_bytes() == canonical, "Canonical in-place save changed content")
    checked = invoke(runner, "check", dst)
    require("nodes 108\n" in checked and "tetrahedra 288\n" in checked, "Box mesh check")
    first = invoke(runner, "solve", src, "--vtk", vtk)
    output = vtk.read_bytes()
    require(invoke(runner, "solve", dst, "--vtk", vtk) == first and vtk.read_bytes() == output,
            "Save/reload changed numerical reconstruction")
    bad_records = [
        ("TOXAL_PROJECT 1", "TOXAL_PROJECT 3"), ("project convecting-wall", "project wall"),
        ("tets wall structured_tet", "tets missing structured_tet"),
        ("steady_heat tets homogeneous", "steady_heat tets missing"),
        ("source steady 0", "source other 0"), ("source steady 0", "source steady 0 extra"),
        ("isotropic 2", "isotropic nan"), ("box 0.5", "box 1e9999"),
        ("8 3 2", "-1 3 2"), ("8 3 2", "200000 1 1"), ("8 3 2", "0 3 2"),
        ("8 3 2", "8x 3 2"), ("cg jacobi", "cg unknown"), ("cg jacobi 2000", "cg jacobi 100001"),
        ("xmin temperature 400", "xnone temperature 400"), ("wall xmax", "other xmax"),
        ("convection 12 300", "convection -1 300"), ("temperature 400", "temperature -1"),
        ("end\n", "boundary steady wall xmin temperature 400\nend\n"),
        ("end\n", ""), ("end\n", "end extra\n"), ("end\n", "end\nproject other\n"),
    ]
    for a, b in bad_records:
        require(a in base, f"Missing test mutation {a}")
        src.write_text(base.replace(a, b), encoding="ascii")
        invoke(runner, "save-as", src, dst, success=False)
        require(dst.read_bytes() == canonical, "Invalid input replaced saved project")
    for content in (b"#" * 65537, b"TOXAL_PROJECT 1\x00\n", base.replace(
            "box 0.5 0.5 0.5", "box 1 1 1e-50").encode("ascii")):
        src.write_bytes(content)
        invoke(runner, "check", src, success=False)
    src.write_text(base.replace("jacobi 2000", "jacobi 1"), encoding="ascii")
    result = subprocess.run([str(runner), "solve", str(src), "--vtk", str(vtk)],
                            capture_output=True, text=True, timeout=90)
    require(result.returncode != 0 and not result.stdout,
            "Nonconverged solve reported a successful study")
    metrics = dict(re.findall(r"\b(\w+)=([^\s]+)", result.stderr))
    require(metrics.keys() >= {"iterations", "initial_residual", "reported_residual", "target_residual"},
            f"Missing convergence diagnostics: {result.stderr}")
    require(int(metrics["iterations"]) == 1, "Wrong failed solve iteration count")
    initial, residual, target = (float(metrics[k]) for k in
                                 ("initial_residual", "reported_residual", "target_residual"))
    require(all(math.isfinite(v) for v in (initial, residual, target)) and residual > target > 0,
            "Invalid failed solve residuals")
    near(target, max(1e-14, 1e-13*initial), 1e-24, "Failed solve residual target")
    require(vtk.read_bytes() == output, "Nonconverged solve replaced previous VTK")
    src.write_text(base, encoding="ascii")
    as_vtk = work / "input.vtk"
    as_vtk.write_bytes(src.read_bytes())
    invoke(runner, "solve", as_vtk, "--vtk", as_vtk, success=False)
    require(as_vtk.read_bytes() == src.read_bytes(), "Result overwrote its input")
    print("Canonical round-trip, repeatable solve, invalid records and preserved destinations verified.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("suite", choices=("wall", "generated", "cube", "persistence", "anisotropic", "two-film", "heated-films"))
    parser.add_argument("runner", type=Path)
    parser.add_argument("fixture", type=Path)
    parser.add_argument("--scipy", action="store_true", help="Also solve the cube with SciPy finite differences")
    parser.add_argument("--large-two-film", action="store_true",
                        help="Run the 8³, 16³ and 32³ dual-film meshes (more memory and time)")
    args = parser.parse_args()
    if args.scipy and args.suite != "cube":
        parser.error("--scipy applies to the cube reference")
    if args.large_two_film and args.suite != "two-film":
        parser.error("--large-two-film applies to the two-film reference")
    with tempfile.TemporaryDirectory() as directory:
        inputs = (args.runner.resolve(), args.fixture.resolve(), Path(directory))
        if args.suite == "cube":
            cube(*inputs, check_scipy=args.scipy)
        elif args.suite == "two-film":
            two_film(*inputs, large=args.large_two_film)
        else:
            suites = {"wall": wall, "generated": generated, "persistence": persistence,
                      "anisotropic": anisotropic, "heated-films": heated_films}
            suites[args.suite](*inputs)
