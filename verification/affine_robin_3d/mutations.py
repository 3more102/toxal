#!/usr/bin/env python3
"""Actual compiled native variants rejected by independent exact face oracle."""
import os
from pathlib import Path
import re,subprocess,sys
if len(sys.argv)!=3:raise SystemExit("mutations.py scoped-build NEW-out")
root=Path(__file__).resolve().parents[2]
build=Path(sys.argv[1]).resolve();out=Path(sys.argv[2]).resolve();out.mkdir(parents=True,exist_ok=False)
source=(root/"src/fem/affine_robin_operator_3d.cpp").read_text()
start=source.index("    for(unsigned i=0;i<3;++i){\n        ExactProductSum ambient_load,residual;")
end=source.index("    // h-weighted gap",start)
old_block=source[start:end]
wide_block="""    Sum net;
    for(unsigned i=0;i<3;++i){
        Sum ambient_load,residual;
        for(unsigned j=0;j<3;++j){
            ambient_load.add(r.matrix[i][j]*ta[j]);
            residual.add(r.matrix[i][j]*d[j]);
        }
        r.load[i]=ambient_load.value();r.residual[i]=residual.value();net.add(r.residual[i]);
    }
    r.net=net.value();
"""
mutants=[
    ("rounded-matrix-before-signed-sums",old_block,wide_block,"sweep79",11),
    ("wrong-cubic-factorial","fac{1,1,2,6}","fac{1,1,2,5}","perm0",5),
    ("wrong-net-moment-denominator","r.net=net.scaled(area,12);","r.net=net.scaled(area,60);","perm0",16),
    ("omit-gap-cross-basis","for(unsigned j=i;j<3;++j)component.add(l[k][j][i]*(scale*d[j]));",
     "for(unsigned j=i;j<i+1;++j)component.add(l[k][j][i]*(scale*d[j]));","perm0",17),
]
for name,old,new,case,field in mutants:
    assert source.count(old)==1,name
    dst=out/name;dst.mkdir();src=dst/"mutant.cpp";src.write_text(source.replace(old,new));driver=dst/"driver"
    subprocess.run([os.environ.get("CXX","c++"),"-std=c++20","-O2",
        "-I",str(root/"include"),"-I",str(root/"src/fem"),
        str(root/"verification/affine_robin_3d/driver.cpp"),str(src),
        str(build/"mesh3d.o"),"-o",str(driver)],check=True,timeout=120)
    cap=subprocess.run([sys.executable,str(root/"verification/affine_robin_3d/verify.py"),str(driver),str(dst/"reference")],capture_output=True,text=True,timeout=120)
    (dst/"rejection.log").write_text(cap.stdout+cap.stderr)
    if cap.returncode==0 or not re.search(rf"AssertionError: \('{case}', {field},",cap.stderr):
        raise RuntimeError(f"{name}: unexpected oracle outcome {cap.stdout+cap.stderr}")
    print(f"EXPECTED_REJECT {name} case={case} output={field}",flush=True)
