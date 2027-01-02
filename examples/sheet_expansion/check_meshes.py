"""Linux audit of uniform expansion and mesh sensitivity on public sheet fixtures."""
import csv
import json
import math
from pathlib import Path
import resource
import subprocess
import sys
import tempfile
import time

from expand import expand

here = Path(__file__).resolve().parent
pcb, solver = map(Path, sys.argv[1:3])
writer = csv.writer(sys.stdout, lineterminator="\n")
writer.writerow(("id", "source", "sheet_sha256", "mx", "my", "mz", "tets", "iterations",
                 "initial_N", "final_N", "imbalance_N", "mean_C", "peak_m", "exact_m",
                 "max_vector_error_m", "relative_to_peak", "max_vm_Pa", "energy_J",
                 "wall_ns", "child_high_water_KiB", "status"))
with tempfile.TemporaryDirectory() as directory:
    path = Path(directory) / "input.json"
    for fixture in ("uniform", "reference", "demo", "shifted"):
        base = here if fixture == "uniform" else here.parent / "pcb_sheet"
        path.write_bytes(subprocess.check_output([pcb.resolve(), base / f"{fixture}.pcb1"], timeout=10))
        for mesh in ([2, 2, 1], [4, 3, 1], [4, 3, 2], [8, 6, 2], [12, 8, 2], [16, 12, 3]):
            key = fixture + "-" + "x".join(map(str, mesh))
            start = time.perf_counter_ns()
            r = expand(solver, path, here / "example_material.json", mesh)
            elapsed = time.perf_counter_ns() - start
            json.dumps(r, allow_nan=False)
            exact = error = relative = ""
            vm = max(r["von_mises_Pa"])
            passed = r["max_nodal_imbalance_N"] < 1e-5 and r["peak_displacement_m"] > 0.
            if fixture == "uniform":
                exact = 1.5e-4 * math.hypot(.04, .03, .0016)
                error = max(math.dist([1.5e-4*v for v in x], d) for x, d in
                            zip(r["nodes_m"], r["displacement_m"], strict=True))
                relative = error/exact
                passed &= error < 2e-12 and vm < .1 and r["strain_energy_J"] < 1e-16
            else:
                passed &= vm > 0 and r["strain_energy_J"] > 0
            writer.writerow((key, sys.argv[3], r["sheet_sha256"], *mesh, len(r["tetrahedra"]),
                             r["iterations"], r["initial_residual_N"], r["final_residual_N"],
                             r["max_nodal_imbalance_N"], r["sheet_mean_C"], r["peak_displacement_m"],
                             exact, error, relative, vm, r["strain_energy_J"], elapsed,
                             resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss, "pass" if passed else "fail"))
            if not passed:
                raise ValueError(key)
