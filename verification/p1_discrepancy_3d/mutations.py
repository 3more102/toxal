#!/usr/bin/env python3
"""Actual source mutation controls for the independent rational oracle."""
import os
from pathlib import Path
import re
import subprocess
import sys

if len(sys.argv)!=3:
    raise SystemExit("usage: mutations.py scoped-build-directory NEW-output-directory")
root=Path(__file__).resolve().parents[2]
build=Path(sys.argv[1]).resolve();out=Path(sys.argv[2]).resolve()
out.mkdir(parents=True,exist_ok=False)
source=(root/"src/fem/p1_discrepancy_3d.cpp").read_text()
mutants=[
    ("drop-mass-cross-term","mass_norm.add(sum);","/* intentionally omit sum */","perm0",0),
    ("difference-after-offset-subtraction",
     "increment[j-1]=(static_cast<Wide>(lhs[t[j]])-lhs[t[0]])-\n                               (static_cast<Wide>(rhs[t[j]])-rhs[t[0]]);",
     "increment[j-1]=d[j]-d[0];","offset0",2),
    ("drop-tensor-xy-coupling","const Wide xy=static_cast<Wide>(k.xy)/dx/dy;",
     "const Wide xy=0;","perm0",3),
]
for name,old,new,first_case,field in mutants:
    assert source.count(old)==1,name
    dst=out/name;dst.mkdir()
    mutated=dst/"mutant.cpp";mutated.write_text(source.replace(old,new))
    driver=dst/"driver"
    subprocess.run([os.environ.get("CXX","c++"),"-std=c++20","-O2",
        "-I",str(root/"include"),str(root/"verification/p1_discrepancy_3d/driver.cpp"),
        str(mutated),str(build/"mesh3d.o"),str(build/"conductivity_3d.o"),"-o",str(driver)],
        check=True,timeout=120)
    cap=subprocess.run([sys.executable,str(root/"verification/p1_discrepancy_3d/verify.py"),
        str(driver),str(dst/"reference")],capture_output=True,text=True,timeout=120)
    (dst/"rejection.log").write_text(cap.stdout+cap.stderr)
    if cap.returncode==0 or not re.search(rf"AssertionError: \('{first_case}', {field},",cap.stderr):
        raise RuntimeError(f"unexpected mutant outcome {name}: {cap.stdout+cap.stderr}")
    print(f"EXPECTED_REJECT {name} case={first_case} output={field}")
