"""Native CLI cross-check for a single-face convection sweep."""
import argparse
import csv
import io
import json
from pathlib import Path
import subprocess
import tempfile

from verify_thermal_project import invoke, near, require, solve

FIELDS = ["film_W_m2_K", "min_K", "max_K", "generated_W", "neumann_out_W",
          "convection_out_W", "fixed_out_W", "balance_defect_W", "max_free_residual_W", "iterations"]
SAMPLES = (48., 0.4, 3., 12., 1.5, 120.)
LENGTH, AREA = 0.5, 0.25 * 0.125


def fixture(tensor, side, film, *, solver="jacobi 2000 1e-13 1e-14"):
    if tensor:  # Pure y conduction with a diagonal anisotropic tensor.
        material = "anisotropic 6 2 3 0 0 0"
        dims, opposite = "0.25 0.5 0.125", ("ymax" if side == "ymin" else "ymin")
    else:
        material = "isotropic 2"
        dims, opposite = "0.5 0.25 0.125", "xmin"
    anchor = f"{opposite} convection 10 400" if tensor else f"{opposite} temperature 400"
    return f"""TOXAL_PROJECT {2 if tensor else 1}
project panel
geometry slab box {dims}
mesh grid slab structured_tet 4 4 2
material solid {material}
study steady steady_heat grid solid
source steady 0
solver steady cg {solver}
boundary steady slab {anchor}
boundary steady slab {side} convection {film} 300
end
"""


def run(runner, work):
    evidence, files = [], {}
    for name, tensor, side in (("isotropic", False, "xmax"),
                               ("tensor-ymin", True, "ymin"),
                               ("tensor-ymax", True, "ymax")):
        saved = work / f"{name}.toxal"
        original = fixture(tensor, side, 12).encode("ascii")
        saved.write_bytes(original)
        command = ("sweep-film", saved, side, *SAMPLES)
        raw = invoke(runner, *command)
        require(raw == invoke(runner, *command), "Repeat changed the sweep CSV.")
        reader = csv.DictReader(io.StringIO(raw))
        require(reader.fieldnames == FIELDS, "Unexpected film sweep CSV columns.")
        rows = [{name: float(value) for name, value in row.items()} for row in reader]
        require([r["film_W_m2_K"] for r in rows] == list(SAMPLES), "Sweep order or coverage changed.")
        for h, row in zip(SAMPLES, rows, strict=True):
            q = 100 / (LENGTH / 2 + 1 / h + (1 / 10 if tensor else 0))
            cold, hot = 300 + q / h, 400 - (q / 10 if tensor else 0)
            near(row["min_K"], cold, 2e-8, "Analytical minimum temperature [K]")
            near(row["max_K"], hot, 2e-8, "Analytical maximum temperature [K]")
            near(row["convection_out_W"], 0 if tensor else q * AREA, 2e-8, "Net convection [W]")
            near(row["fixed_out_W"], 0 if tensor else -q * AREA, 2e-8, "Fixed power [W]")
            near(row["balance_defect_W"], 0, 2e-8, "Energy balance [W]")
            direct_path = work / "direct.toxal"
            direct_path.write_text(fixture(tensor, side, h), encoding="ascii")
            direct, (points, _, temperatures, flux) = solve(runner, direct_path, work / "direct.vtk")
            for field in FIELDS[1:]:
                require(row[field] == direct[field], f"{name}/{h}: {field} differs from a direct solve.")
            axis = 1 if tensor else 0
            sign = -1 if side == "ymin" else 1
            at = (lambda p: p[axis]) if sign > 0 else (lambda p: LENGTH - p[axis])
            near(max(abs(t - (hot - q * at(p) / 2)) for p, t in zip(points, temperatures)),
                 0, 2e-8, "Full affine field error [K]")
            for f in flux:
                for a, component in enumerate(f):
                    near(component, sign*q if a == axis else 0, 2e-8, "Signed cell flux [W/m^2]")
            evidence.append(dict(case=name, coefficient=h, predicted_cold_K=cold,
                                 predicted_hot_K=hot, predicted_through_power_W=q * AREA, **row))
        require(saved.read_bytes() == original, "Film sweep changed the input project.")
        files[name] = raw
        if not tensor:
            normal = saved

    # Weak film meets the deliberately loose tolerance at the starting
    # guess. A later ordinary film fails CG; the sweep must emit no rows.
    brief = work / "short.toxal"
    fail = ("TOXAL_PROJECT 1\nproject panel\ngeometry slab box 0.5 0.25 0.125\n"
            "mesh grid slab structured_tet 4 4 2\nmaterial solid isotropic 2\n"
            "study steady steady_heat grid solid\nsource steady 0\n"
            "solver steady cg jacobi 1 1e-13 1e-10\n"
            "boundary steady slab xmin convection 0.1 300\n"
            "boundary steady slab xmax convection FILM 400\nend\n")
    brief.write_text(fail.replace("FILM", "1e-12"), encoding="ascii")
    invoke(runner, "solve", brief)
    brief.write_text(fail.replace("FILM", "12"), encoding="ascii")
    invoke(runner, "solve", brief, success=False)
    bad = [(normal, (), "side"), (normal, ("xmax",), "between 1 and 32"),
           (normal, ("right", 12), "Unknown box side"), (normal, ("xmin", 12), "convecting"),
           (normal, ("zmax", 12), "convecting")]
    bad += [(normal, ("xmax", h), "finite and positive") for h in ("nan", "inf", 0, -2, "12x")]
    bad += [(normal, ("xmax", *range(1, 34)), "between 1 and 32"),
            (normal, ("xmax", "2", "2.0"), "Duplicate"),
            (brief, ("xmax", "1e-12", 12), "sample 2")]
    for path, args, reason in bad:
        r = subprocess.run([str(runner), "sweep-film", str(path), *map(str, args)],
                           capture_output=True, text=True, timeout=90)
        require(r.returncode > 0 and not r.stdout and reason in r.stderr,
                f"Unexpected rejection: {path.name}/{args}: {r}")
    return evidence, files, len(bad)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("runner", type=Path)
    parser.add_argument("--evidence", type=Path)
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as temp:
        results, csv_files, controls = run(args.runner.resolve(), Path(temp))
    if args.evidence:
        args.evidence.mkdir(parents=True, exist_ok=True)
        for name, rows in csv_files.items():
            (args.evidence / f"{name}.csv").write_bytes(rows.encode("ascii"))
        (args.evidence / "comparison.json").write_text(
            json.dumps(results, indent=2, allow_nan=False) + "\n", encoding="ascii")
    print(f"{len(results)} sweep vs analytical/direct comparisons, {controls} rejection controls.")
