"""Independent exact-resistance checks and Linux native-shell mutation controls."""
from fractions import Fraction as F
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile


def verify(python, runner, out):
    out.mkdir()
    receipts = []
    for name, dim, grid, k, h, hot, ambient in (
        ("install-hot-wall", ("0.5","0.5","0.5"), (4,2,2), 2,12,400,300),
        ("install-cool-wall", ("0.25","0.4","0.2"), (3,2,1), 3,8,290,350),
    ):
        length, width, height = map(F, dim)
        q = F(hot-ambient)/(length/k+F(1,h))
        power=q*width*height
        model=out/f"{name}.toxal"
        model.write_text(f"TOXAL_PROJECT 1\nproject {name}\ngeometry wall box {' '.join(dim)}\n"
                         f"mesh tets wall structured_tet {' '.join(map(str,grid))}\nmaterial homogeneous isotropic {k}\n"
                         "study steady steady_heat tets homogeneous\nsource steady 0\nsolver steady cg jacobi 2000 1e-13 1e-14\n"
                         f"boundary steady wall xmin temperature {hot}\nboundary steady wall xmax convection {h} {ambient}\nend\n")
        field=out/f"{name}.vtk"
        r=subprocess.run([str(runner),"solve",str(model),"--vtk",str(field)],capture_output=True,check=True,text=True)
        (out/f"{name}.summary").write_text(r.stdout)
        values=dict(line.split()for line in r.stdout.splitlines()[1:])
        tokens=field.read_text().split()
        n=int(tokens[tokens.index("POINTS")+1]);m=int(tokens[tokens.index("CELLS")+1])
        start=tokens.index("POINTS")+3
        points=[tuple(F(x)for x in tokens[start+i*3:start+i*3+3])for i in range(n)]
        tstart=tokens.index("temperature")+5
        t=[F(x)for x in tokens[tstart:tstart+n]]
        fstart=tokens.index("heat_flux")+2
        flux=[tuple(F(x)for x in tokens[fstart+i*3:fstart+i*3+3])for i in range(m)]
        assert n==(grid[0]+1)*(grid[1]+1)*(grid[2]+1) and m==6*grid[0]*grid[1]*grid[2]
        terr=max(abs(v-(F(hot)-q*p[0]/k))for p,v in zip(points,t))
        ferr=max(abs(v-w)for vec in flux for v,w in zip(vec,(q,0,0)))
        perr=abs(F(values["convection_out_W"])-power)
        assert terr<F("2e-8")and ferr<F("1e-6")and perr<F("2e-8")
        receipts.append(dict(name=name,nodes=n,tets=m,exact_flux=str(q),exact_power=str(power),
                             max_temperature_error=float(terr),max_flux_component_error=float(ferr),power_error=float(perr)))
    # Entry point from an installed isolated wheel, from non-source cwd.
    def check(selected, expected, needle, flag="--check-solver"):
        r=subprocess.run([str(python),"-I","-m","toxal_desktop",flag,"--runner",str(selected)],
                         capture_output=True,text=True,cwd=out,timeout=60)
        assert r.returncode==expected and needle in r.stdout,(r.returncode,r.stdout,r.stderr)
        return {"exit":r.returncode,"stdout":r.stdout}
    controls={"native":check(runner,0,"Functional smoke: OK")}
    # Actual native runs, selectively corrupt a single artifact/result.
    with tempfile.TemporaryDirectory(prefix="toxal smoke adversary ") as temp:
        for mode in ("version-only","wrong-summary","truncated-field","wrong-temperature","wrong-flux","wrong-input","missing-vtk","extra-vtk"):
            candidate=Path(temp)/mode
            code=f"""#!{sys.executable}
import pathlib,subprocess,sys
args=sys.argv[1:]
if args==['--version']:
 print('toxal-run 0.8.0');raise SystemExit(0)
if {mode!r}=='version-only':raise SystemExit(0)
r=subprocess.run([{str(runner)!r},*args],capture_output=True,check=True)
f=pathlib.Path(args[-1]);t=f.read_text();summary=r.stdout.decode()
mode={mode!r}
if mode=='wrong-summary':summary=summary.replace('project install-hot-wall','project wrong')
elif mode=='truncated-field':f.write_text(t[:300])
elif mode=='wrong-temperature':
 a,b=t.split('LOOKUP_TABLE default\\n',1);lines=b.splitlines();lines[0]='999';f.write_text(a+'LOOKUP_TABLE default\\n'+'\\n'.join(lines)+'\\n')
elif mode=='wrong-flux':
 a,b=t.split('VECTORS heat_flux double\\n',1);lines=b.splitlines();lines[0]='0 0 0';f.write_text(a+'VECTORS heat_flux double\\n'+'\\n'.join(lines)+'\\n')
elif mode=='wrong-input':pathlib.Path(args[1]).write_text('changed')
elif mode=='missing-vtk':f.unlink()
elif mode=='extra-vtk':f.write_text(t+'extra redirection\\n')
print(summary,end='')
"""
            candidate.write_text(code)
            candidate.chmod(0o755)
            controls[mode]=check(candidate,1,"Functional smoke")
    controls["missing-executable"]=check(out/"missing",1,"was not found")
    controls["wrong-executable"]=check(python,1,"did not report a Toxal SDK version")
    controls["qt-missing"]=check(runner,1,"Functional smoke: OK","--check-install")
    (out/"oracle.json").write_text(json.dumps(receipts,indent=2,sort_keys=True)+"\n")
    (out/"controls.json").write_text(json.dumps(controls,indent=2,sort_keys=True)+"\n")
    print("independent analytical cases",len(receipts),"native entry/mutation controls",len(controls))


if __name__=="__main__":
    if os.name!="posix":raise SystemExit("Linux/POSIX replay only; not Windows qualification.")
    verify(*(Path(x).absolute()for x in sys.argv[1:]))
