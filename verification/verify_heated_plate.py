"""Check 2-D anisotropic conduction in an internally heated rectangular box."""
import argparse
import csv
from functools import lru_cache
import itertools
import json
import math
from pathlib import Path
import tempfile

from verify_thermal_project import near, require, solve

A,B,C=0.68,0.42,0.12
KX,KY,KZ=2.0,7.0,4.0
Q,REF=920.0,300.0
TERMS=129

def project(n,swap=False):
    kx,ky=(KY,KX) if swap else (KX,KY)
    return f"""TOXAL_PROJECT 2
project heated-plate
geometry sample box {A} {B} {C}
mesh grid sample structured_tet {n} {n} {max(2,n//2)}
material solid anisotropic {kx} {ky} {KZ} 0 0 0
study steady steady_heat grid solid
source steady {Q}
solver steady cg ic0 2000 1e-12 1e-14
boundary steady sample xmin temperature {REF}
boundary steady sample xmax temperature {REF}
boundary steady sample ymin temperature {REF}
boundary steady sample ymax temperature {REF}
end
"""

# Expand uniform Q into odd sine modes in x, and solve an independent ODE for each y-mode.
@lru_cache(maxsize=40000)
def analytical(x,y,count=TERMS):
    u,ux,uy=0.,0.,0.
    for n in range(1,2*count,2):
        p=n*math.pi/A
        lam=p*math.sqrt(KX/KY)
        k=4*Q/(n*math.pi*KX*p*p)
        below,above=math.exp(-lam*y),math.exp(-lam*(B-y))
        den=1+math.exp(-lam*B)
        shape=1-(below+above)/den
        deriv=lam*(below-above)/den
        sx=math.sin(p*x)
        u+=k*sx*shape
        ux+=k*p*math.cos(p*x)*shape
        uy+=k*sx*deriv
    return (REF+u,-KX*ux,-KY*uy)

def expected_axis_power(count=4096):
    xout,yout=[],[]
    for n in range(1,2*count,2):
        p=n*math.pi/A
        lam=p*math.sqrt(KX/KY)
        k=4*Q/(n*math.pi*KX*p*p)
        f=2*math.tanh(lam*B/2)/lam
        xout.append(2*C*KX*k*p*f)
        yout.append(2*C*KY*k*(2/p)*lam*math.tanh(lam*B/2))
    # Sum the constant B term in closed form, using sum over odd 1/n² = pi²/8.
    return Q*A*B*C-math.fsum(xout),math.fsum(yout)

def metrics_for(data,n):
    pts,cells,t,f=data
    expected=6*n*n*max(2,n//2)
    require(len(cells)==len(f)==expected, "Unexpected VTK axis subdivisions or field size")
    close_enough=2e-10
    count=[0]*4
    square_t,square_flux=[],[]
    face=[]
    for tet,flux in zip(cells,f):
        p=[pts[i] for i in tet]
        x,y,_=[math.fsum(s[i] for s in p)/4 for i in range(3)]
        u,qx,qy=analytical(round(x,12),round(y,12))
        num=math.fsum(t[i] for i in tet)/4
        require(all(map(math.isfinite,(num,*flux))),"Nonfinite field")
        square_t.append((u-num)**2)
        square_flux.append(math.dist((qx,qy,0),flux)**2)
        for j,(axis,cap,sign) in enumerate(((0,0.,-1),(0,A,1),(1,0.,-1),(1,B,1))):
            cap_pts=[s for s in p if abs(s[axis]-cap)<close_enough]
            if len(cap_pts)!=3:
                continue
            a,b,c=cap_pts; u1,u2=[b[i]-a[i] for i in range(3)],[c[i]-a[i] for i in range(3)]
            axes=[i for i in range(3) if i!=axis]; m,l=axes
            area=abs(u1[m]*u2[l]-u1[l]*u2[m])/2
            count[j]+=1;face.append((j,area,sign*flux[axis]))
    require(all(x==2*n*max(2,n//2) for x in count), "Incomplete surface triangle set")
    power=[math.fsum(a*f for k,a,f in face if k==j) for j in range(4)]
    for axis,length in ((0,B),(1,A)):
        for j in (2*axis,2*axis+1):
            near(math.fsum(a for k,a,f in face if k==j),length*C,1e-12,"Face area")
    mid=min(range(len(pts)),key=lambda i:math.dist(pts[i],(A/2,B/2,C/2)))
    return dict(tets=expected,center_node_temperature=t[mid],
        centroid_temperature_rms_K=math.sqrt(math.fsum(square_t)/len(cells)),
        centroid_flux_vector_rms_W_m2=math.sqrt(math.fsum(square_flux)/len(cells)),
        vtk_raw_x_caps_W=power[0]+power[1],vtk_raw_y_caps_W=power[2]+power[3])

def run(runner,output):
    xpow,ypow=expected_axis_power()
    near(xpow+ypow,Q*A*B*C,5e-7,"Continuum total power")
    center=analytical(A/2,B/2)[0]
    near(center,analytical(A/2,B/2,512)[0],1e-6,"Series truncation control")
    rows=[]
    with tempfile.TemporaryDirectory() as d:
        files=(Path(d)/"plate.toxal",Path(d)/"plate.vtk")
        for swap,n in [*( (False,i) for i in (4,8,16,24)),(True,24)]:
            files[0].write_text(project(n,swap),encoding="ascii")
            summary,values=solve(runner,*files)
            for k,want in (("generated_W",Q*A*B*C),("fixed_out_W",Q*A*B*C),("balance_defect_W",0.0)):
                near(summary[k],want,1e-7,k)
            row=dict(n=n,swapped_tensor=swap,**metrics_for(values,n),energy_balance_W=summary["balance_defect_W"],
                     iterations=int(summary["iterations"]))
            rows.append(row)
    regular=rows[:-1]; fine=regular[-1]; negative=rows[-1]
    for k in ("centroid_temperature_rms_K","centroid_flux_vector_rms_W_m2"):
        require(all(a[k]>b[k] for a,b in itertools.pairwise(regular)),f"Refinement did not improve {k}")
    require(fine["centroid_temperature_rms_K"]<.08 and
            fine["centroid_flux_vector_rms_W_m2"]<8.0, "Fine mesh field regression")
    # Raw P1 face gradients are not the conservative Dirichlet reactions.
    # This loose convergence guard does not certify boundary watt accuracy.
    for k,exact in (("vtk_raw_x_caps_W",xpow),("vtk_raw_y_caps_W",ypow)):
        require(abs(fine[k]-exact)<abs(regular[0][k]-exact) and abs(fine[k]-exact)<.25*exact,
                f"Approximate face flux {k} did not approach continuum")
    require(negative["centroid_temperature_rms_K"]>10*fine["centroid_temperature_rms_K"]
            and abs(negative["vtk_raw_x_caps_W"]-xpow)>2., "Swapped tensor was not caught")
    report=dict(center_analytical_K=center,continuum_x_caps_W=xpow,continuum_y_caps_W=ypow,rows=rows)
    if output:
        output.mkdir(exist_ok=True,parents=True)
        (output/"report.json").write_text(json.dumps(report,indent=2)+"\n",encoding="utf-8")
        with (output/"mesh_error.csv").open("w",newline="") as f:
            w=csv.DictWriter(f,list(rows[0]));w.writeheader();w.writerows(rows)
    print(json.dumps(report,indent=2))

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("runner",type=Path);p.add_argument("--output",type=Path)
    args=p.parse_args();run(args.runner.resolve(),args.output)
