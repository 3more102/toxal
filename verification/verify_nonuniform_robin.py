"""Manufactured heated box with nonuniform film flux and an independent modal solution."""
import argparse
import csv
from functools import lru_cache
import json
import math
from pathlib import Path
import tempfile
from unittest.mock import patch

from verify_heated_plate import A,B,C,KX,KY,REF,Q,project
from verify_fixed_face_reactions import reconstruct
from verify_thermal_project import near,require,solve

H=18.
FIXED=((1,0.,-1),(1,B,1))
FILMS=((0,0.,"convection",H,REF),(0,A,"convection",H,REF))


def input_project(n):
    lines=project(n).replace("project heated-plate","project nonuniform-robin")
    for cap in ("xmin","xmax"):
        lines=lines.replace(f"sample {cap} temperature {REF}",f"sample {cap} convection {H} {REF}")
    return lines


@lru_cache(maxsize=None)
def modes(count):
    answer=[]
    for m in range(1,2*count,2):
        p=m*math.pi/B
        alpha=p*math.sqrt(KY/KX)
        u0=4*Q/(m*math.pi*KY*p*p)
        denom=KX*alpha*math.tanh(alpha*A/2)+H
        answer.append((p,alpha,u0,denom))
    return tuple(answer)


@lru_cache(maxsize=10000)
def analytic(x,y,count=193):
    # u = sum of sin(p*y) times 1-D forced Helmholtz solutions at each p.
    return REF+math.fsum(u0*math.sin(p*y)*
                        (1-H*(math.exp(-alpha*x)+math.exp(-alpha*(A-x)))/
                         ((1+math.exp(-alpha*A))*denom))
                        for p,alpha,u0,denom in modes(count))


def cap_oracle(count=2048):
    return math.fsum(H*C*u0*(1-H/denom)*2/p for p,_,u0,denom in modes(count))


def lump(area,rho):
    # Wrong per-node load, but exactly the same total integrated film heat.
    return (area*math.fsum(rho)/9,)*3


def evaluate(runner,out=None):
    exact=cap_oracle()
    near(exact,cap_oracle(1024),1e-8,"Integrated oracle truncation tolerance")
    rows=[]
    with tempfile.TemporaryDirectory() as work:
        p,v=(Path(work)/name for name in ("box.toxal","box.vtk"))
        for n in (4,8,16,24):
            p.write_text(input_project(n),encoding="ascii")
            m,data=solve(runner,p,v)
            pts,cells,temps,_=data
            rms=math.sqrt(math.fsum((t-analytic(x,y))**2 for (x,y,_),t in zip(pts,temps))/len(pts))
            recovered=reconstruct(data,FIXED,Q,FILMS)
            with patch("verify_fixed_face_reactions.consistent_load",lump):
                wrong=reconstruct(data,FIXED,Q,FILMS)
            film=recovered["external_out"]
            film_error=max(abs(f-exact) for f in film)
            near(math.fsum(film),m["convection_out_W"],2e-8,"Native film power")
            near(math.fsum(wrong["external_out"]),m["convection_out_W"],2e-8,"Mutant identical film total")
            near(recovered["fixed_sum"],m["fixed_out_W"],2e-8,"Native constrained reaction")
            near(recovered["fixed_sum"]+math.fsum(film),Q*A*B*C,2e-8,"Total reconstructed balance")
            near(recovered["free_abs_max"],0.,2e-8,"Consistent nodal balance")
            require(wrong["free_abs_max"]>5e-6,"Equal lumping must fail the local gate")
            rows.append(dict(n=n,tetrahedra=len(cells),rms_K=rms,xmin_film_W=film[0],
                             xmax_film_W=film[1],film_max_error_W=film_error,
                             y_fixed_W=recovered["fixed_sum"],free_residual_W=recovered["free_abs_max"],
                             lumped_free_residual_W=wrong["free_abs_max"]))
    require(all(b["rms_K"]<a["rms_K"] and b["film_max_error_W"]<a["film_max_error_W"]
                for a,b in zip(rows,rows[1:])),"Expected mesh refinement to improve field and film")
    require(rows[-1]["rms_K"]<.025 and rows[-1]["film_max_error_W"]<.01*exact,
            "Fine mesh must match temperature and film power oracle")
    report=dict(cap_oracle_W=exact,total_generation_W=Q*A*B*C,
                fixed_oracle_W=Q*A*B*C-2*exact,rows=rows)
    if out is not None:
        out.mkdir(parents=True,exist_ok=True)
        (out/"nonuniform_robin.json").write_text(json.dumps(report,indent=2)+"\n",encoding="ascii")
        with (out/"nonuniform_robin.csv").open("w",newline="") as f:
            w=csv.DictWriter(f,list(rows[0]));w.writeheader();w.writerows(rows)
    print(json.dumps(report,indent=2))


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("runner",type=Path)
    ap.add_argument("--output",type=Path)
    args=ap.parse_args()
    evaluate(args.runner.resolve(),args.output)
