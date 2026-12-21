"""Exact signed mixed-boundary reaction tests with exported P1 fields."""
from argparse import ArgumentParser
import json
import math
from pathlib import Path
import tempfile

from verify_fixed_face_reactions import consistent_load, reconstruct
from verify_thermal_project import near, require, solve


def evaluate(runner):
    # On the unit simplex f=6*x+12*y. Analytic integrals against (1-x-y,x,y).
    for got,want in zip(consistent_load(.5,(0,6,12)),(.75,1.,1.25)):
        near(got,want,1e-14,"Consistent P1 triangle quadrature, not equal lumping")

    fixed=((0,0.,-1),)
    rows=[]
    with tempfile.TemporaryDirectory() as work:
        p,v=(Path(work)/name for name in ("mixed.toxal","mixed.vtk"))
        for grid in ((6,2,1),(5,4,3),(12,6,4)):
            for direction in (1,-1):
                nx,ny,nz=grid
                # T=350 + s*(50-150*x), q=s*(300,37.5,-22.5).
                # In the reversed case the film supplies heat, rather than removing it.
                loads=((0,.5,"convection",12,350-50*direction),
                       (1,0.,"outward_flux",-37.5*direction,0.),
                       (1,.25,"outward_flux",37.5*direction,0.),
                       (2,0.,"outward_flux",22.5*direction,0.),
                       (2,.125,"outward_flux",-22.5*direction,0.))
                names=("xmax","ymin","ymax","zmin","zmax")
                bc="\n".join(f"boundary steady wall {name} {kind} {value}"+
                             (f" {ambient}" if kind=="convection" else "")
                             for name,(_,_,kind,value,ambient) in zip(names,loads))
                p.write_text(f"""TOXAL_PROJECT 2
project mixed-reaction-audit
geometry wall box 0.5 0.25 0.125
mesh tets wall structured_tet {nx} {ny} {nz}
material solid anisotropic 2 3 4 0.25 -0.15 0.10
study steady steady_heat tets solid
source steady 0
solver steady cg ic0 3000 1e-13 1e-14
boundary steady wall xmin temperature {350+50*direction}
{bc}
end
""",encoding="ascii")
                metrics,data=solve(runner,p,v)
                terr=max(abs(t-(350+direction*(50-150*x)))
                         for (x,_,_),t in zip(data[0],data[2]))
                qerr=max(math.dist(q,tuple(direction*g for g in (300,37.5,-22.5)))
                         for q in data[3])
                near(terr,0,2e-8,"Affine temperature oracle")
                near(qerr,0,2e-8,"Tensor Fourier oracle")
                result=reconstruct(data,fixed,0.,loads)
                old=reconstruct(data,fixed,0.)
                no_neumann=reconstruct(data,fixed,0.,loads[:1])
                exact=[direction*x for x in (9.375,-2.34375,2.34375,2.8125,-2.8125)]
                for got,want in zip(result["external_out"],exact):
                    near(got,want,2e-8,"Signed per-face film or Neumann oracle")
                near(result["fixed_sum"],-exact[0],2e-8,"Signed fixed reaction oracle")
                near(result["fixed_sum"],metrics["fixed_out_W"],2e-8,"Reconstruction vs native")
                near(result["free_abs_max"],0,2e-8,"All free nodes: equilibrium")
                require(old["free_abs_max"]>.1,"Omitting all natural boundaries must fail")
                require(no_neumann["free_abs_max"]>.01,"Omitting cancelling Neumann loads must fail")
                rows.append(dict(grid=grid,orientation=direction,tetrahedra=len(data[1]),
                                 temperature_max_error_K=terr,flux_max_error_W_m2=qerr,
                                 fixed_out_W=result["fixed_sum"],natural_faces_out_W=result["external_out"],
                                 corrected_free_max_W=result["free_abs_max"],
                                 old_free_max_W=old["free_abs_max"],
                                 skip_neumann_free_max_W=no_neumann["free_abs_max"]))
    print(json.dumps(rows,indent=2))

if __name__=="__main__":
    parser=ArgumentParser(description=__doc__)
    parser.add_argument("runner",type=Path)
    evaluate(parser.parse_args().runner.resolve())
