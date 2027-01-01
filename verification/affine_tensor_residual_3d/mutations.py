#!/usr/bin/env python3
"""Three native source mutants rejected by the independent strong/face oracle."""
import os
from pathlib import Path
import re,subprocess,sys
if len(sys.argv)!=3:raise SystemExit("mutations.py scoped-build NEW-out")
root=Path(__file__).resolve().parents[2]
build=Path(sys.argv[1]).resolve();out=Path(sys.argv[2]).resolve();out.mkdir(parents=True,exist_ok=False)
source=(root/"src/fem/affine_tensor_residual_3d.cpp").read_text()
mutants=[
    ("omit-affine-flux-divergence","r[a]=static_cast<W>(mat.source[a])-l.div;","r[a]=static_cast<W>(mat.source[a]);"),
    ("double-count-shared-face-indicator","const W split=indicator/std::sqrt(W{2});","const W split=indicator;"),
    ("use-face-average-instead-of-vertex-flux","return local[cell].q[static_cast<std::size_t>(j-t.begin())];",
     "V avg{};for(const auto& q:local[cell].q)for(unsigned k=0;k<3;++k)avg[k]+=q[k]/4;return avg;"),
]
for name,old,new in mutants:
    assert source.count(old)==1,name
    d=out/name;d.mkdir();src=d/"mutant.cpp";src.write_text(source.replace(old,new));driver=d/"driver"
    subprocess.run([os.environ.get("CXX","c++"),"-std=c++20","-O2","-I",str(root/"include"),
        str(root/"verification/affine_tensor_residual_3d/driver.cpp"),str(src),
        str(build/"mesh3d.o"),str(build/"conductivity_3d.o"),"-o",str(driver)],check=True,timeout=120)
    cap=subprocess.run([sys.executable,str(root/"verification/affine_tensor_residual_3d/verify.py"),str(driver),str(d/"reference")],capture_output=True,text=True,timeout=120)
    (d/"rejection.log").write_text(cap.stdout+cap.stderr)
    if cap.returncode==0 or not re.search(r"AssertionError: \('mixed0', 'global', 0,",cap.stderr):
        raise RuntimeError(f"{name}: unexpected oracle result: {cap.stdout+cap.stderr}")
    print(f"EXPECTED_REJECT {name} case=mixed0 output=global")
