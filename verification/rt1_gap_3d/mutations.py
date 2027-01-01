#!/usr/bin/env python3
"""Native source mutants detected by independent exact monomial oracle."""
import os
from pathlib import Path
import re
import subprocess
import sys
if len(sys.argv)!=3:raise SystemExit("mutations.py scoped-build NEW-out")
root=Path(__file__).resolve().parents[2]
build=Path(sys.argv[1]).resolve();out=Path(sys.argv[2]).resolve();out.mkdir(parents=True,exist_ok=False)
source=(root/"src/fem/rt1_constitutive_gap_3d.cpp").read_text()
mutants=[
    ("omit-quadratic-rt1-correction","b[a][d]=v[i][d]/2+v[j][d]/2-dx[d]*df/8;","b[a][d]=v[i][d]/2+v[j][d]/2;"),
    ("omit-inverse-conductivity","q=inv.apply(q);","/* deliberately omit inverse material factor */"),
    ("omit-cross-basis-mass","for(unsigned j=a;j<10;++j) sum+=l[j][a]*b[j][d];","for(unsigned j=a;j<a+1;++j) sum+=l[j][a]*b[j][d];"),
]
for name,old,new in mutants:
    assert source.count(old)==1,name
    d=out/name;d.mkdir()
    code=d/"mutant.cpp";code.write_text(source.replace(old,new));driver=d/"driver"
    subprocess.run([os.environ.get("CXX","c++"),"-std=c++20","-O2","-I",str(root/"include"),
        str(root/"verification/rt1_gap_3d/driver.cpp"),str(code),
        str(build/"mesh3d.o"),str(build/"conductivity_3d.o"),"-o",str(driver)],check=True,timeout=120)
    cap=subprocess.run([sys.executable,str(root/"verification/rt1_gap_3d/verify.py"),str(driver),str(d/"reference")],capture_output=True,text=True,timeout=120)
    (d/"rejection.log").write_text(cap.stdout+cap.stderr)
    if cap.returncode==0 or not re.search(r"AssertionError: \('perm0', 0,",cap.stderr):
        raise RuntimeError(f"{name} unexpected result: {cap.stdout+cap.stderr}")
    print(f"EXPECTED_REJECT {name} case=perm0 output=0")
