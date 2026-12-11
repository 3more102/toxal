#!/usr/bin/env python3
"""Compare two Toxal Gmsh readers with alternating order and exact output gates."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import resource
import shutil
import statistics

from run_thermal_m4_baseline import (
    PHASE_NAMES, export_msh, imported_stats, measure, need, read_vtk, structured_wall, validate,
)

def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("before", type=Path)
    parser.add_argument("after", type=Path)
    parser.add_argument("out", type=Path)
    parser.add_argument("--size", type=int, default=48)
    parser.add_argument("--repeats", type=int, default=5)
    parser.add_argument("--cap-mib", type=int, default=1200)
    a = parser.parse_args()
    need(2 <= a.size <= 48 and 5 <= a.repeats <= 20 and 64 <= a.cap_mib <= 32768,
         "unsupported mesh size, repeat count, or memory cap")
    prlimit = shutil.which("prlimit")
    need(prlimit is not None, "Linux prlimit is required")
    cap = a.cap_mib * (1 << 20)
    need(all(v == resource.RLIM_INFINITY or cap <= v for v in resource.getrlimit(resource.RLIMIT_AS)),
         "requested cap exceeds an inherited limit")
    a.out.mkdir()
    mesh = a.out / "wall.msh"
    pts, cells = structured_wall(a.size)
    identity = export_msh(mesh, pts, cells, a.size)
    del pts, cells
    argv = [str(mesh), "--material", "wall", "2", "--temperature", "fixed", "400",
            "--convection", "convection", "12", "300", "--balance-report", "--phase-timings"]
    paths = {"before": a.before.resolve(), "after": a.after.resolve()}
    env = {**os.environ, "OMP_NUM_THREADS": "1", "MKL_NUM_THREADS": "1", "OPENBLAS_NUM_THREADS": "1"}
    affinity = os.sched_getaffinity(0)
    cpu = min(affinity)
    summary = {}
    samples = {k: [] for k in paths}
    dofs = a.size * (a.size+1)**2

    def run(label, tag, suffix):
        command = [prlimit, f"--as={cap}:{cap}", "--", str(paths[label]), *argv, *suffix]
        wall, rss, data = measure(command, a.out / f"{label}-{tag}.txt", env, imported_stats)
        validate(data, a.size)
        need(int(data["active_dofs"]) == dofs, "active DOF mismatch")
        phases = data.pop("phases_s")
        need(all(0 <= t <= wall for t in phases.values()), "invalid import timing")
        return {"wall_s":wall, "peak_rss_kib":rss, "phases":phases}, data

    os.sched_setaffinity(0, {cpu})
    try:
        audits = {}
        for label in paths:
            vtk = a.out / f"{label}.vtk"
            _, audit = run(label, "audit", ["--vtk", str(vtk)])
            # The largest audit validates all nodal data using the independent
            # analytical reference; exact VTK identity validates the second.
            if label == "before":
                pts, cells, error = read_vtk(vtk, a.size)
                del pts, cells
            audits[label] = (sha(vtk), audit)
        need(audits["before"] == audits["after"], "VTK or analytical diagnostics differ")
        for i in range(a.repeats):
            order = list(paths)
            if i % 2:
                order.reverse()
            for label in order:
                timed, data = run(label, str(i+1), [])
                need(data == audits[label][1], "timed diagnostics differ from audit")
                samples[label].append(timed)
    finally:
        os.sched_setaffinity(0, affinity)
    for label, runs in samples.items():
        summary[label] = {
            "binary_sha256":sha(paths[label]),
            "samples":runs,
            "median_wall_s":statistics.median(r["wall_s"] for r in runs),
            "median_peak_rss_kib":statistics.median(r["peak_rss_kib"] for r in runs),
            "median_phases_s":{p:statistics.median(r["phases"][p] for r in runs) for p in PHASE_NAMES},
        }
    report = {"cap_bytes":cap, "cpu":cpu, "tetrahedra":6*a.size**3, "active_dofs":dofs,
              "mesh_sha256":identity, "vtk_sha256":audits["before"][0], "max_nodal_error_k":error,
              "shared_diagnostics":audits["before"][1], "comparison":summary}
    (a.out / "comparison.json").write_text(json.dumps(report,indent=2)+"\n", encoding="ascii")
    for label, data in summary.items():
        print(label, data["median_wall_s"], data["median_peak_rss_kib"], data["median_phases_s"])


if __name__ == "__main__":
    main()
