#!/usr/bin/env python3
"""Deliberately desynchronize one native quadrature consumer at a time."""
import os
from pathlib import Path
import subprocess
import sys
if len(sys.argv)!=3:raise SystemExit("mutations.py scoped-build NEW-out")
root=Path(__file__).resolve().parents[2]
build=Path(sys.argv[1]).resolve();out=Path(sys.argv[2]).resolve();out.mkdir(parents=True,exist_ok=False)
names=["diffusion_3d","energy_balance_3d","conservative_face_heat_3d","affine_robin_operator_3d",
       "constrained_diffusion","diffusion_nullspace","conductivity_3d","p1_flux_3d","mesh3d","tetrahedron_h1",
       "csr_matrix","csr_parallel_matvec","conjugate_gradient","incomplete_cholesky","ic0_apply_dispatch"]
mutants=[
    ("solver-ignores-selected-robin-rule","diffusion_3d","for (const auto& quadrature : robin_rule)",
     "for (const auto& quadrature : triangle_face_degree_two_quadrature)",
     "stationary_robin_actual_assembled_solver_opt_in_recovers_affine_field"),
    ("energy-audit-ignores-selected-rule","energy_balance_3d","for (const auto& q : robin_rule)",
     "for (const auto& q : triangle_face_degree_two_quadrature)",
     "stationary_robin_actual_assembled_solver_opt_in_recovers_affine_field"),
    ("face-reconciliation-ignores-selected-rule","conservative_face_heat_3d","for (const auto& q : robin_face_quadrature_3d(rule))",
     "for (const auto& q : triangle_face_degree_two_quadrature)",
     "stationary_robin_conservative_face_rate_uses_same_selected_rule"),
]
flags=[os.environ.get("CXX","c++"),"-std=c++20","-O2","-pthread","-ffunction-sections","-fdata-sections",
       "-I",str(root/"include"),"-I",str(root/"src/fem"),"-I",str(root/"src/linalg"),"-I",str(root/"tests")]
for name,module,old,new,test in mutants:
    src=(root/"src/fem"/f"{module}.cpp").read_text();assert src.count(old)==1,name
    d=out/name;d.mkdir();cpp=d/"mutant.cpp";cpp.write_text(src.replace(old,new));obj=d/"mutant.o";sim=d/"tests"
    subprocess.run([*flags,"-c",str(cpp),"-o",str(obj)],check=True,timeout=180)
    objs=[str(obj if x==module else build/f"{x}.o") for x in names]
    subprocess.run([*flags,"-Wl,--gc-sections",str(root/"tests/test_main.cpp"),str(root/"tests/test_stationary_robin_quadrature_3d.cpp"),*objs,"-o",str(sim)],check=True,timeout=180)
    run=subprocess.run([str(sim)],text=True,capture_output=True,timeout=120)
    (d/"rejection.log").write_text(run.stdout+run.stderr)
    if run.returncode==0 or f"[FAIL] {test}:" not in run.stderr:
        raise RuntimeError(f"{name}: unexpected result {run.stdout+run.stderr}")
    print(f"EXPECTED_REJECT {name} native={test}",flush=True)
