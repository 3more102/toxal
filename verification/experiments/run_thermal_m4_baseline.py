#!/usr/bin/env python3
"""Export a shared thermal fixture and measure a repeated Toxal-only baseline."""
import argparse
import hashlib
import itertools
import json
import math
import os
from pathlib import Path
import platform
import shutil
import statistics
import subprocess
from time import perf_counter

TOL = 2e-7
PHASE_KEYS = ("Timing mesh import [s]", "Timing problem binding [s]",
              "Timing assembly and solve [s]", "Timing diagnostics [s]")
PHASE_NAMES = ("import_s", "binding_s", "assembly_and_solve_s", "diagnostics_s")
NAMES = ("fixed", "convection", "yminus", "yplus", "zminus", "zplus")


def need(condition, message):
    if not condition:
        raise ValueError(message)


def temp_error(x, t):
    return abs(t - (400. - 150.*x))


def read_vtk_temperature(path, n):
    tok = path.read_text().split()
    ip = tok.index("POINTS")
    count = (n+1)**3
    need(tok[ip+1:ip+3] == [str(count), "double"], "unexpected node count or type")
    pts = [tuple(map(float, tok[j:j+3])) for j in range(ip+3, ip+3+3*count, 3)]
    ie = tok.index("CELLS")
    cells = 6*n**3
    need(tok[ie+1:ie+3] == [str(cells), str(cells*5)], "unexpected tetra connectivity size")
    by_cell = [tuple(map(int, tok[j:j+5])) for j in range(ie+3, ie+3+5*cells, 5)]
    it = tok.index("CELL_TYPES")
    need(tok[it+1:it+2] == [str(cells)] and set(tok[it+2:it+2+cells]) == {"10"} and
         all(c[0] == 4 and len(set(c[1:])) == 4 and min(c[1:]) >= 0 and max(c[1:]) < count
             for c in by_cell), "invalid P1 tetra connectivity")
    iv = tok.index("POINT_DATA")
    need(tok[iv+1:iv+8] == [str(count), "SCALARS", "temperature", "double", "1", "LOOKUP_TABLE", "default"],
         "unexpected temperature schema")
    u = list(map(float, tok[iv+8:iv+8+count]))
    need(len(u) == count and all(math.isfinite(t) for t in u), "invalid temperature field")
    return pts, [c[1:] for c in by_cell], u


def read_vtk(path, n):
    pts, cells, u = read_vtk_temperature(path, n)
    max_error = max(temp_error(x, t) for (x, y, z), t in zip(pts, u))
    need(max_error <= TOL, f"nodal analytical error {max_error} K")
    return pts, cells, max_error


def wall_points(n):
    coords = [i*(.5/n) if i < n else .5 for i in range(n+1)]
    return [(x,y,z) for z in coords for y in coords for x in coords]


def wall_tet_offsets(size):
    opposite = 1+size+size*size
    ring = (1, 1+size, size, size+size*size, size*size, 1+size*size)
    return tuple((0,a,b,opposite) for a,b in zip(ring,ring[1:]+ring[:1]))


def wall_tetrahedra(n):
    size = n+1
    offsets = wall_tet_offsets(size)
    for k,j,i in itertools.product(range(n),repeat=3):
        v = i+size*(j+size*k)
        for a,b,c,d in offsets:
            yield (v+a,v+b,v+c,v+d)


def structured_wall(n):
    """Independent construction of the benchmark's documented six-tet split."""
    return wall_points(n), list(wall_tetrahedra(n))


def wall_boundary_faces(pts, cells, n):
    faces = {}
    for c in cells:
        for f in itertools.combinations(c, 3):
            tags = [2*i+s for i in range(3) for s in (0,1)
                    if all(pts[v][i] == .5*s for v in f)]
            if tags:
                need(len(tags) == 1 and tuple(sorted(f)) not in faces, "invalid or repeated exterior face")
                faces[tuple(sorted(f))] = tags[0]
    need(all(sum(t == i for t in faces.values()) == 2*n*n for i in range(6)),
         "missing boundary faces")
    return faces


def export_msh(path, pts, cells, n, *, boundary_names=NAMES):
    faces = wall_boundary_faces(pts, cells, n)
    lines = ["$MeshFormat","2.2 0 8","$EndMeshFormat","$PhysicalNames","7"]
    lines += [f'2 {i+1} "{name}"' for i, name in enumerate(boundary_names)] + ['3 7 "wall"']
    lines += ["$EndPhysicalNames","$Nodes",str(len(pts))]
    lines += [f"{i} " + " ".join(format(v, ".17g") for v in xyz) for i, xyz in enumerate(pts, 1)]
    lines += ["$EndNodes","$Elements",str(len(cells)+len(faces))]
    for i, (f, t) in enumerate(sorted(faces.items()), 1):
        lines.append(f"{i} 2 2 {t+1} {t+1} " + " ".join(str(v+1) for v in f))
    for i, c in enumerate(cells, len(faces)+1):
        lines.append(f"{i} 4 2 7 7 " + " ".join(str(v+1) for v in c))
    lines += ["$EndElements", ""]
    data = "\n".join(lines).encode("ascii")
    path.write_bytes(data)
    return hashlib.sha256(data).hexdigest()


def measure(command, path, env, parser=None):
    # close_fds=False allows posix_spawn for an absolute wrapper/binary.
    # Nonstandard Python descriptors are noninheritable by default.
    with path.open("w+", encoding="ascii") as out:
        begin = perf_counter()
        with subprocess.Popen(command, stdout=out, env=env, close_fds=False) as child:
            _, raw, usage = os.wait4(child.pid, 0)
            elapsed = perf_counter()-begin
            child.returncode = os.waitstatus_to_exitcode(raw)
            need(child.returncode == 0, f"{path.name}: runner failed: {child.returncode}")
        out.seek(0)
        lines = out.read().splitlines()
        data = (parser(lines) if parser else dict(line.split() for line in lines if line.strip()))
    return elapsed, usage.ru_maxrss, data


def imported_stats(lines):
    keyval = dict(line.split(": ", 1) for line in lines if ": " in line)
    lo,hi = map(float,keyval["Scalar range"].split(" to "))
    return {"phases_s":{name:float(keyval[key]) for name,key in zip(PHASE_NAMES,PHASE_KEYS)},
            "active_dofs":keyval["FEM free nodes"],"temperature_residual_w":keyval["True residual"],
            "nodes":keyval["Nodes"],"tetrahedra":keyval["Tetrahedra"],"max_K":hi,"min_K":lo,
            "convection_out_W":keyval["FEM Robin outward heat [W]"],
            "fixed_out_W":keyval["FEM constrained-node outward reaction [W]"],
            "balance_defect_W":keyval["FEM signed energy balance defect [W]"],
            "iterations":keyval["CG iterations"]}


def validate(data, n):
    need(int(data["nodes"]) == (n+1)**3 and int(data["tetrahedra"]) == 6*n**3,
         "runner geometry count mismatch")
    checks = (("max_K",400.),("min_K",325.),("convection_out_W",75.),
              ("fixed_out_W",-75.),("balance_defect_W",0.))
    for key, ref in checks:
        need(abs(float(data[key])-ref) <= TOL, f"{key} exceeds analytical gate")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("runner",type=Path)
    p.add_argument("fixture",type=Path)
    p.add_argument("output",type=Path)
    p.add_argument("--sizes",type=int,nargs="+",default=[8,16,32])
    p.add_argument("--repeats",type=int,default=3)
    p.add_argument("--shared-only",action="store_true",
                   help="generate the common mesh independently; skip the native project path")
    p.add_argument("--memory-limit-mib",type=int,help="optional child process address-space cap")
    p.add_argument("--mesh-runner",type=Path,help="optional native Toxal Gmsh import executable")
    a = p.parse_args()
    need(platform.system() == "Linux", "rss units and CPU affinity require Linux")
    import resource
    need(1 <= a.repeats <= 20 and all(2 <= n <= 48 for n in a.sizes)
         and len(set(a.sizes)) == len(a.sizes), "invalid benchmark size or repeat count")
    need((not a.shared_only or a.mesh_runner) and (a.shared_only or max(a.sizes)<=32),
         "use --shared-only and --mesh-runner above the native 196608-cell project limit")
    soft, hard = resource.getrlimit(resource.RLIMIT_AS)
    need(a.memory_limit_mib is None or 64 <= a.memory_limit_mib <= 131072,
         "invalid address-space cap")
    cap = None if a.memory_limit_mib is None else a.memory_limit_mib * (1 << 20)
    if cap is not None:
        need(all(v == resource.RLIM_INFINITY or cap <= v for v in (soft,hard)),
             "requested cap exceeds an inherited address-space limit")
    limiter = shutil.which("prlimit") if cap is not None else None
    need(cap is None or limiter is not None, "prlimit required for explicit cap")
    prefix = [] if limiter is None else [limiter,f"--as={cap}:{cap}","--"]
    a.output.mkdir(exist_ok=False)
    paths = {"runner":str(a.runner.resolve()), "fixture":str(a.fixture.resolve())}
    seed=a.fixture.read_text(encoding="ascii")
    need(seed.count("structured_tet 8 3 2") == 1, "unsupported fixture template")
    affinity = os.sched_getaffinity(0)
    cpu = min(affinity)
    os.sched_setaffinity(0, {cpu})  # inherited by each measured fresh process
    env = {**os.environ, "OMP_NUM_THREADS":"1","MKL_NUM_THREADS":"1","OPENBLAS_NUM_THREADS":"1"}
    records = []
    try:
        for n in a.sizes:
            if a.shared_only:
                pts,cells = structured_wall(n)
                error = None
            else:
                project = a.output / f"wall-{n}.toxal"
                project.write_text(seed.replace("structured_tet 8 3 2",f"structured_tet {n} {n} {n}"),
                                   encoding="ascii")
                cmd = prefix + [paths["runner"],"solve",str(project)]
                vtk = a.output / f"audit-{n}.vtk"
                _,_,quality = measure(cmd+["--vtk",str(vtk)],a.output / f"audit-{n}.txt",env)
                validate(quality,n)
                pts, cells, error = read_vtk(vtk,n)
            mesh_path=a.output / f"wall-{n}.msh"
            digest = export_msh(mesh_path,pts,cells,n)
            cell_count, node_count = len(cells), len(pts)
            del cells, pts
            entry={"n":n,"tetrahedra":cell_count,"nodes":node_count,"active_dofs":n*(n+1)**2,
                   "mesh_sha256":digest}
            if not a.shared_only:
                runs = []
                for k in range(a.repeats):
                    wall, rss, d = measure(cmd,a.output / f"run-{n}-{k+1}.txt",env)
                    validate(d,n)
                    runs.append({"wall_s":wall,"peak_rss_kib":rss,"iterations":int(d["iterations"]),
                                 "balance_defect_w":float(d["balance_defect_W"])})
                entry.update(max_nodal_error_k=error,runs=runs,
                             median_wall_s=statistics.median(r["wall_s"] for r in runs),
                             median_peak_rss_kib=statistics.median(r["peak_rss_kib"] for r in runs))
            if a.mesh_runner:
                imported = prefix + [str(a.mesh_runner.resolve()),str(mesh_path),"--material","wall","2",
                            "--temperature","fixed","400","--convection","convection","12","300",
                            "--balance-report","--phase-timings"]
                imported_vtk=a.output / f"import-audit-{n}.vtk"
                _,_,qa=measure(imported+["--vtk",str(imported_vtk)],
                              a.output / f"import-audit-{n}.txt",env,imported_stats)
                validate(qa,n)
                need(int(qa["active_dofs"]) == entry["active_dofs"], "imported active DOFs differ")
                imp_pts,imp_cells,imp_error=read_vtk(imported_vtk,n)
                need(export_msh(a.output / f"roundtrip-{n}.msh",imp_pts,imp_cells,n)==digest,
                     "Imported solve did not preserve common node and tetrahedron connectivity")
                del imp_pts,imp_cells
                samples=[]
                for k in range(a.repeats):
                    wall,rss,data=measure(imported,a.output / f"import-run-{n}-{k+1}.txt",
                                          env,imported_stats)
                    validate(data,n)
                    need(int(data["active_dofs"]) == entry["active_dofs"], "timed active DOFs differ")
                    phases = data["phases_s"]
                    need(all(math.isfinite(x) and x >= 0 for x in phases.values()) and
                         0 < sum(phases.values()) <= wall, "invalid internal timing")
                    samples.append({"wall_s":wall,"peak_rss_kib":rss,"phases_s":phases,
                                    "temperature_residual_w":float(data["temperature_residual_w"]),
                                    "iterations":int(data["iterations"]),
                                    "balance_defect_w":float(data["balance_defect_W"])})
                entry["shared_mesh_import"]={"runs":samples,"max_nodal_error_k":imp_error,
                    "median_wall_s":statistics.median(v["wall_s"] for v in samples),
                    "sample_wall_range_s":[min(v["wall_s"] for v in samples),
                                           max(v["wall_s"] for v in samples)],
                    "median_phases_s":{p:statistics.median(v["phases_s"][p] for v in samples)
                                       for p in PHASE_NAMES},
                    "max_normalized_balance_defect":max(abs(v["balance_defect_w"]) for v in samples)/75.,
                    "max_normalized_nodal_error":imp_error/75.,
                    "median_peak_rss_kib":statistics.median(v["peak_rss_kib"] for v in samples)}
            records.append(entry)
            sample=entry["shared_mesh_import"] if a.shared_only else entry
            print(n,cell_count,entry["active_dofs"],f'{sample["median_wall_s"]:.6f}',
                  sample["median_peak_rss_kib"],f'{sample["max_nodal_error_k"]:.3e}',flush=True)
    except (OSError, ValueError, KeyError) as error:
        (a.output/"failure.json").write_text(
            json.dumps({"case_n":n,"error":str(error),"completed_size_records":records},indent=2)+"\n",
            encoding="utf-8")
        raise
    finally:
        os.sched_setaffinity(0,affinity)
    cpuinfo=Path("/proc/cpuinfo").read_text().splitlines()
    model=next((line.split(":",1)[1].strip() for line in cpuinfo
                if line.startswith("model name") and ":" in line),"unknown")
    report={"case":"Toxal-M4-steady-wall-P1-v1","system":platform.platform(),
            "cpu_model":model,"cpu_affinity":[cpu],
            "child_virtual_address_space_cap_bytes":cap,
            "inherited_soft_address_space_limit":soft,
            "threads":{"OMP_NUM_THREADS":1,"MKL_NUM_THREADS":1,"OPENBLAS_NUM_THREADS":1},
            "scope":("shared mesh only; no native project processed" if a.shared_only else
                     "fresh runner process, including native mesh construction, solve and text results; excludes VTK"),
            "mesh_source":"independent structured_wall" if a.shared_only else "audited native project",
            "setup_matches_competitors":False,"quality_gate_abs":TOL,
            "engines":{"TOXAL":"measured","COMSOL":"not_measured","ANSYS_MECHANICAL":"not_measured"},
            "records":records}
    if not a.shared_only:
        report["runner_binary_sha256"]=hashlib.sha256(a.runner.read_bytes()).hexdigest()
    if a.mesh_runner:
        report["mesh_runner_binary_sha256"]=hashlib.sha256(a.mesh_runner.read_bytes()).hexdigest()
        report["shared_mesh_scope"]="fresh Gmsh importer, solve and report; excludes VTK; separate solver defaults"
        report["shared_mesh_solver"]={"method":"CG","preconditioner":"Jacobi",
                                      "relative_tolerance":1e-12,"absolute_tolerance":0.0,
                                      "precision":"binary64"}
    (a.output/"baseline.json").write_text(json.dumps(report,indent=2)+"\n",encoding="ascii")


if __name__=="__main__":
    main()
