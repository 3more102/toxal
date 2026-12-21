"""Exercise signed uniform-load sweeps against direct runs and a slab oracle."""

import argparse
import csv
import io
import json
import math
from pathlib import Path
import subprocess
import tempfile

from verify_thermal_project import invoke, near, require, solve

LENGTH, WIDTH, HEIGHT = .5, .25, .125
VOLUME = LENGTH * WIDTH * HEIGHT
SAMPLES = (640., -1280., 0., 1280., -640.)
HEADER = ("source_W_m3,min_K,max_K,generated_W,neumann_out_W,convection_out_W,"
          "fixed_out_W,balance_defect_W,max_free_residual_W,iterations")


def fixture(source, refinement):
    return f"""TOXAL_PROJECT 1
project panel
geometry slab box {LENGTH} {WIDTH} {HEIGHT}
mesh grid slab structured_tet {4*refinement} {2*refinement} {refinement}
material solid isotropic 2
study steady steady_heat grid solid
source steady {source}
solver steady cg ic0 2000 1e-13 1e-14
boundary steady slab xmin temperature 300
boundary steady slab xmax temperature 300
end
"""


def run(runner, work):
    saved, direct = [work / name for name in ("saved.toxal", "direct.toxal")]
    evidence, csv_files = [], {}
    for refinement in (1, 2, 4):
        original = fixture(80, refinement)
        saved.write_text(original, encoding="ascii")
        command = ("sweep-source", saved, *SAMPLES)
        raw = invoke(runner, *command)
        require(raw == invoke(runner, *command), "Sweep repeat changed CSV")
        require(saved.read_text(encoding="ascii") == original, "Sweep modified source project")
        reader = csv.DictReader(io.StringIO(raw))
        require(reader.fieldnames == HEADER.split(","), "Unexpected source sweep columns")
        rows = [{key: float(value) for key, value in row.items()} for row in reader]
        require([row["source_W_m3"] for row in rows] == list(SAMPLES), "Order or sign lost")
        csv_files[f"source_grid_{refinement}.csv"] = raw
        for source, row in zip(SAMPLES, rows, strict=True):
            direct.write_text(fixture(source, refinement), encoding="ascii")
            reference, (points, cells, temperatures, _) = solve(runner, direct, work / "field.vtk")
            require(all(row[key] == reference[key] for key in HEADER.split(",")[1:]),
                    "Sweep summary differs from an independent direct CLI solve")
            # Equal-temperature ends; no flow through the four long sides.
            # -k T'' = source, T(x)=300+source*x*(L-x)/(2*k), k=2.
            delta = source * LENGTH**2 / 16
            t_error = max(abs(t - (300 + source*x*(LENGTH-x)/4))
                          for (x, _, _), t in zip(points, temperatures))
            centroid_rms = math.sqrt(math.fsum(
                (sum(temperatures[n] for n in cell)/4 - (
                    300 + source*x*(LENGTH-x)/4))**2
                for cell in cells
                for x in (sum(points[n][0] for n in cell)/4,)
            ) / len(cells))
            near(row["min_K"], 300 + min(0, delta), 2e-8, "Minimum temperature [K]")
            near(row["max_K"], 300 + max(0, delta), 2e-8, "Maximum temperature [K]")
            near(t_error, 0, 2e-8, "Full field max error [K]")
            near(row["generated_W"], source * VOLUME, 1e-10, "Generated power [W]")
            near(row["fixed_out_W"], source * VOLUME, 1e-9, "Signed fixed-face reaction [W]")
            near(row["balance_defect_W"], 0, 1e-9, "Net energy balance [W]")
            evidence.append(dict(refinement=refinement, predicted_temperature_change_K=delta,
                                 predicted_heat_W=source*VOLUME, max_nodal_error_K=t_error, centroid_rms_K=centroid_rms, **row))
    for source in SAMPLES:
        errors = [r["centroid_rms_K"] for r in evidence if r["source_W_m3"] == source]
        if source:
            for coarse, fine in zip(errors, errors[1:]):
                near(coarse / fine, 4., 2e-5, f"Second-order centroid error ratio: {source}")
        else:
            require(errors == [0, 0, 0], "Zero-load control is not exactly uniform")

    bad = [((), "between 1 and 32"), (tuple(range(33)), "between 1 and 32"),
           (("0", "-0"), "Duplicate"), (("640", "6.4e2"), "Duplicate"),
           ((0, -1000000), "sample 2")]
    bad += [((value,), "finite") for value in ("nan", "Inf", "2k", "1e999")]
    for samples, reason in bad:
        r = subprocess.run([str(runner), "sweep-source", str(saved), *map(str, samples)],
                           capture_output=True, text=True, timeout=90)
        require(r.returncode > 0 and not r.stdout and reason in r.stderr,
                f"Rejected sweep must emit no table: {samples}: {r}")
    return {"cases": evidence, "rejected_controls": len(bad)}, csv_files


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("runner", type=Path)
    parser.add_argument("--evidence", type=Path)
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as tmp:
        evidence, files = run(args.runner.resolve(), Path(tmp))
    if args.evidence:
        args.evidence.mkdir(parents=True, exist_ok=True)
        for name, rows in files.items():
            (args.evidence / name).write_text(rows, encoding="ascii", newline="")
    print(json.dumps(evidence, indent=2, allow_nan=False))
