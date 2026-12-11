#!/usr/bin/env python3
"""Matched shareable transient slab fixture and independently audited Toxal baseline."""
import argparse
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import platform
import shutil
import statistics

from run_thermal_m4_baseline import export_msh, measure, need, read_vtk_temperature, structured_wall

L = 0.5
K = 2.0
C = 20.0
Q = 3200.0
T0 = 300.0
HORIZON = 0.25
STEPS = 16
VOLUME = L**3
TEMP_SCALE = Q*L**2/(8*K)
ENERGY_SCALE = Q*VOLUME*HORIZON
ENERGY_KEYS = ("heat_content_j","source_j","neumann_j","robin_j","dirichlet_j")
PHASES = ("import_s","binding_s","transient_s","output_s")
WALL_NAMES = ("xminus","xplus","yminus","yplus","zminus","zplus")


def exact_temperature(x,t):
    if t == 0. or x == 0. or x == L:
        return T0
    z = math.pi*x/L
    decay = K*t/C*(math.pi/L)**2
    return T0 + Q*x*(L-x)/(2*K) - 4*Q*L**2/(K*math.pi**3)*math.fsum(
        math.sin(m*z)*math.exp(-decay*m*m)/m**3 for m in range(1,80,2))


def exact_heat(t):
    if t == 0.:
        return C*VOLUME*T0
    decay = K*t/C*(math.pi/L)**2
    return C*VOLUME*(T0 + Q*L**2/(12*K) - 8*Q*L**2/(K*math.pi**4)*math.fsum(
        math.exp(-decay*m*m)/m**4 for m in range(1,80,2)))


def pairs(tokens):
    need(len(tokens)%2 == 0, "unexpected CLI key/value schema")
    data = dict(zip(tokens[::2],tokens[1::2]))
    need(len(data)*2 == len(tokens), "duplicate CLI keys")
    return data


def parse_summary(lines):
    for tag in ("steps ", "max_abs_energy_balance_residual ", "thermal_summary ", "phase_timing "):
        need(sum(line.startswith(tag) for line in lines)==1, "missing or duplicate result line: "+tag)
    return (pairs(next(x for x in lines if x.startswith("steps ")).split()) |
            pairs(next(x for x in lines if x.startswith("max_abs_energy_balance_residual ")).split()) |
            pairs(next(x for x in lines if x.startswith("thermal_summary ")).split()[1:]) |
            pairs(next(x for x in lines if x.startswith("phase_timing ")).split()[1:]))


def caps(n):
    return 60/n**2+.03, 90/n**2+.05


def validate_summary(row,n,wall):
    need(int(row["steps"]) == STEPS and float(row["final_time"]) == HORIZON,
         "unexpected simulation horizon")
    need(int(row["nodes"]) == (n+1)**3 and int(row["tetrahedra"]) == 6*n**3,
         "geometry counts differ")
    phases={key:float(row[key]) for key in PHASES}
    need(all(math.isfinite(t) and t>=0 for t in phases.values()) and
         0 < math.fsum(phases.values()) <= wall, "invalid phase timing")
    temp_gate,energy_gate=caps(n)
    need(abs(float(row["min_temperature"])-T0) <= 2e-9 and
         abs(float(row["max_temperature"])-exact_temperature(L/2,HORIZON)) <= temp_gate,
         "temperature extrema miss the exact solution")
    heat,source,neumann,robin,dirichlet=(float(row[k]) for k in ENERGY_KEYS)
    need(abs(source-ENERGY_SCALE)<2e-9 and neumann==0. and robin==0.,
         "constant source or insulation gate failed")
    need(dirichlet<0 and abs(heat-exact_heat(HORIZON)) <= energy_gate and
         abs(dirichlet-(exact_heat(HORIZON)-exact_heat(0)-ENERGY_SCALE)) <= energy_gate,
         "final heat or boundary exchange misses the independent solution")
    need(abs(heat-exact_heat(0)-source-dirichlet) <= 2e-8 and
         0 <= float(row["max_abs_energy_balance_residual"]) <= 2e-8,
         "discrete first-law gate failed")
    need(int(row["iterations"]) > 0, "expected a nontrivial solve")
    return phases


def audit_ledger(path,n):
    energy=exact_heat(0.)
    peak_closure=0.
    peak_heat_error=0.
    total_in=total_out=0.
    rows=[]
    with path.open(newline="") as f:
        for i,d in enumerate(csv.DictReader(f),1):
            t=i*HORIZON/STEPS
            need(int(d["step"]) == i and float(d["time_s"]) == t,"ledger time-grid mismatch")
            heat,source,neumann,robin,dirichlet,residual=(
                float(d[k]) for k in ("heat_content_J","source_energy_J","neumann_energy_J",
                                      "robin_energy_J","dirichlet_energy_J","balance_residual_J"))
            need(abs(source-ENERGY_SCALE/STEPS) <= 2e-9 and neumann==0. and robin==0.,
                 "ledger energy inputs are not as prescribed")
            closure=abs(heat-energy-source-dirichlet)
            need(dirichlet<0 and closure<=2e-8 and abs(residual)<=2e-8, "per-step first law failed")
            peak_closure=max(peak_closure,closure)
            peak_heat_error=max(peak_heat_error,abs(heat-exact_heat(t)))
            total_in+=source
            total_out+=dirichlet
            energy=heat
            rows.append(d)
    need(len(rows)==STEPS, "incomplete energy ledger")
    need(peak_heat_error <= caps(n)[1], "analytical heat-history gate failed")
    return {"step_closure_j":peak_closure,"peak_heat_error_j":peak_heat_error,
            "source_j":total_in,"dirichlet_j":total_out,
            "heat_content_j":energy}


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("runner",type=Path)
    p.add_argument("out",type=Path)
    p.add_argument("--sizes",type=int,nargs="+",default=[8,16,32])
    p.add_argument("--repeats",type=int,default=5)
    p.add_argument("--cap-mib",type=int,default=1200)
    a=p.parse_args()
    need(platform.system()=="Linux", "this sample's RSS/affinity metrics require Linux")
    need(1<=a.repeats<=20 and 64<=a.cap_mib<=16384 and
         len(set(a.sizes))==len(a.sizes) and all(4<=n<=48 and n%2==0 for n in a.sizes),
         "unsupported repeat count, cap or mesh size")
    prlimit=shutil.which("prlimit")
    need(prlimit is not None,"prlimit is required for the matched cap")
    a.out.mkdir()
    cpu_set=os.sched_getaffinity(0)
    cpu=min(cpu_set)
    cap=a.cap_mib*(1<<20)
    env={**os.environ,"OMP_NUM_THREADS":"1","MKL_NUM_THREADS":"1","OPENBLAS_NUM_THREADS":"1"}
    report={"fixture":"Toxal-M4-transient-fixed-wall-P1-v1","cpu":cpu,"cap_bytes":cap,
            "system":platform.platform(),
            "cpu_model":next((line.split(":",1)[1].strip() for line in Path("/proc/cpuinfo").read_text().splitlines()
                              if line.startswith("model name")),"unknown"),
            "steps":STEPS,"dt_s":HORIZON/STEPS,"horizon_s":HORIZON,
            "physics":{"box_edge_m":L,"conductivity_w_mk":K,"capacity_j_m3k":C,"source_w_m3":Q,
                       "initial_k":T0,"dirichlet":{"xminus":T0,"xplus":T0},
                       "adiabatic":list(WALL_NAMES[2:])},
            "solver":{"scheme":"Crank–Nicolson","linear":"Jacobi CG","relative_tolerance":1e-11,
                      "absolute_tolerance":0.},
            "engines":{"TOXAL":"measured","COMSOL":"not_measured","ANSYS_MECHANICAL":"not_measured"},
            "temperature_normalizer_k":TEMP_SCALE,"energy_normalizer_j":ENERGY_SCALE,
            "runner_sha256":hashlib.sha256(a.runner.read_bytes()).hexdigest(),"records":[]}
    os.sched_setaffinity(0,{cpu})
    try:
        for n in a.sizes:
            pts,cells=structured_wall(n)
            mesh=a.out/f"wall-{n}.msh"
            digest=export_msh(mesh,pts,cells,n,boundary_names=WALL_NAMES)
            del pts,cells
            cmd=[prlimit,f"--as={cap}:{cap}","--",str(a.runner.resolve()),str(mesh),
                 "--material","wall",str(K),"--capacity","wall",str(C),"--initial",str(T0),
                 "--dt",str(HORIZON/STEPS),"--steps",str(STEPS),"--scheme","cn",
                 "--temperature","xminus",str(T0),"--temperature","xplus",str(T0),
                 "--source",str(Q),"--phase-timings"]
            vtk=a.out/f"audit-{n}.vtk"
            csv_path=a.out/f"audit-{n}.csv"
            wall,_,ref=measure(cmd+["--vtk",str(vtk),"--energy-csv",str(csv_path)],
                               a.out/f"audit-{n}.txt",env,parse_summary)
            validate_summary(ref,n,wall)
            pts,cells,temps=read_vtk_temperature(vtk,n)
            err=max(abs(t-exact_temperature(x,HORIZON)) for (x,y,z),t in zip(pts,temps))
            need(err <= caps(n)[0],"all-node analytical temperature gate failed")
            # Equal volumes on this independently verified structured mesh.
            need(digest==export_msh(a.out/f"roundtrip-{n}.msh",pts,cells,n,boundary_names=WALL_NAMES),"mesh identity changed")
            p1_heat=C*VOLUME*math.fsum(math.fsum(temps[j] for j in cell)*.25
                                      for cell in cells)/len(cells)
            del pts,cells,temps
            energy=audit_ledger(csv_path,n)
            need(abs(p1_heat-energy["heat_content_j"])<=2e-8,"independent P1 energy disagrees")
            need(all(abs(energy[key]-float(ref[key])) <= 2e-8 for key in
                     ("heat_content_j","source_j","dirichlet_j")),"summary and ledger disagree")
            samples=[]
            for i in range(a.repeats):
                wall,rss,row=measure(cmd,a.out/f"run-{n}-{i+1}.txt",env,parse_summary)
                times=validate_summary(row,n,wall)
                need(all(row[k]==ref[k] for k in row if k not in PHASES),"repeat numerical summary differed")
                samples.append({"end_to_end_s":wall,"rss_kib":rss,"phases":times})
            report["records"].append({"n":n,"tetrahedra":6*n**3,"active_nodes":(n-1)*(n+1)**2,
                "mesh_sha256":digest,"runs":samples,"cg_iterations":int(ref["iterations"]),
                "max_error_k":err,"normalized_nodal_error":err/TEMP_SCALE,
                "final_heat_error_j":abs(p1_heat-exact_heat(HORIZON)),
                "normalized_dirichlet_exchange_error":
                    abs(energy["dirichlet_j"]-(exact_heat(HORIZON)-exact_heat(0)-ENERGY_SCALE))/ENERGY_SCALE,
                "max_discrete_closure_j":energy["step_closure_j"],
                "peak_heat_history_error_j":energy["peak_heat_error_j"],
                "median_end_to_end_s":statistics.median(r["end_to_end_s"] for r in samples),
                "median_rss_kib":statistics.median(r["rss_kib"] for r in samples),
                "median_phases_s":{key:statistics.median(r["phases"][key] for r in samples) for key in PHASES}})
            print(n,6*n**3,f"nodal={err:.6g}K",f"heat={p1_heat-exact_heat(HORIZON):.6g}J",flush=True)
    except (OSError,ValueError,KeyError) as error:
        (a.out/"failure.json").write_text(json.dumps({"failed_n":n,"error":str(error),
                                                    "completed":report["records"]},indent=2)+"\n")
        raise
    finally:
        os.sched_setaffinity(0,cpu_set)
    (a.out/"report.json").write_text(json.dumps(report,indent=2)+"\n",encoding="utf-8")


if __name__=="__main__":
    main()
