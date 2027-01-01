#!/usr/bin/env python3
"""Independent rational Cartesian polynomial expansion on triangle r,s."""
import csv
from decimal import Decimal,localcontext
from fractions import Fraction as F
from itertools import permutations,chain
from math import factorial,nextafter,inf
from pathlib import Path
import random,subprocess,sys

def add(x,y):
    out=x.copy()
    for k,v in y.items():out[k]=out.get(k,F(0))+v
    return {k:v for k,v in out.items() if v}
def mul(a,b):
    out={}
    for i,x in a.items():
        for j,y in b.items():
            k=(i[0]+j[0],i[1]+j[1]);out[k]=out.get(k,F(0))+x*y
    return {k:v for k,v in out.items() if v}
def scale(a,x):return {k:v*x for k,v in a.items() if v*x}
def linear(values,shapes):
    out={}
    for v,s in zip(values,shapes):out=add(out,scale(s,F(v)))
    return out
def integral(poly):
    # Integral over reference r,s triangle; physical ratio = 2*area.
    return sum(F(factorial(i)*factorial(j),factorial(i+j+2))*v for (i,j),v in poly.items())
def decimal(x):return Decimal(x.numerator)/Decimal(x.denominator)
def oracle(points,h,a,u):
    p=[[F(x) for x in v] for v in points]
    x=[p[1][i]-p[0][i] for i in range(3)];y=[p[2][i]-p[0][i] for i in range(3)]
    c=[x[1]*y[2]-x[2]*y[1],x[2]*y[0]-x[0]*y[2],x[0]*y[1]-x[1]*y[0]]
    area=decimal(sum(v*v for v in c)).sqrt()/2
    shapes=[{(0,0):F(1),(1,0):F(-1),(0,1):F(-1)},{(1,0):F(1)},{(0,1):F(1)}]
    hh=linear(h,shapes);aa=linear(a,shapes);uu=linear(u,shapes)
    diff=add(uu,scale(aa,-1))
    def physical(p):return 2*area*decimal(integral(p))
    # Independent expansion into Cartesian r,s monomials, no barycentric
    # factorial moment code reused from the native implementation.
    matrix=[physical(mul(mul(hh,i),j)) for i in shapes for j in shapes]
    load=[physical(mul(mul(hh,aa),i)) for i in shapes]
    residual=[physical(mul(mul(hh,diff),i)) for i in shapes]
    net=physical(mul(hh,diff))
    gap=physical(mul(mul(hh,diff),diff)).sqrt()
    return [area,*matrix,*load,*residual,net,gap]

def main():
    if len(sys.argv)!=3:raise SystemExit("verify.py driver NEW-out")
    driver=Path(sys.argv[1]).resolve();out=Path(sys.argv[2]);out.mkdir(parents=True,exist_ok=False)
    rng=random.Random(7718)
    unit=[[0.,0.,0.],[1.,0.,0.],[0.,1.,0.]]
    cases=[]
    def add(name,p,h,a,u,state="ok"):cases.append((name,p,h,a,u,state))
    for i,p in enumerate(permutations(range(3))):
        points=[[1.,2.,-1.],[2.,3.,1.],[-1.,4.,2.]]
        add(f"perm{i}",[points[j] for j in p],[[0.,2.,5.][j] for j in p],
            [[-3.,2.,4.][j] for j in p],[[1.,-2.,3.][j] for j in p])
    for i in range(120):
        s=2.**rng.randrange(-16,17);x,y,z=[rng.randrange(-10,11)*s for _ in range(3)]
        points=[[x,y,z],[x+s,y+s/4,z-s/8],[x-s/2,y+2*s,z+s]]
        amp=10.**rng.choice([-120,-60,0,60,120]);coeff=10.**rng.choice([-100,-40,0,40,100])
        h=[rng.randrange(0,12)*coeff for _ in range(3)]
        a=[rng.randrange(-12,13)*amp for _ in range(3)]
        u=[rng.randrange(-12,13)*amp for _ in range(3)]
        add(f"sweep{i}",points,h,a,u)
    add("cubic",unit,[1.,0.,0.],[1.,0.,0.],[0.,0.,0.])
    add("zero_h",unit,[0.,0.,0.],[1e308,-1e308,1e308],[1e308,-1e308,1e308])
    add("common",unit,[1e-200]*3,[1e308]*3,[1e308]*3)
    add("near_common",unit,[1e-200,2e-200,3e-200],[1e300]*3,[nextafter(1e300,inf),1e300,1e300])
    add("scale_large",unit,[1e200]*3,[0.]*3,[1e-100]*3)
    add("scale_small",unit,[1e-200]*3,[0.]*3,[1e100]*3)
    add("bad_h",unit,[1.,-1.,1.],[0.]*3,[0.]*3,"invalid")
    add("bad_geometry",[[0.,0.,0.],[1.,0.,0.],[1.,0.,0.]],[1.]*3,[0.]*3,[0.]*3,"invalid")
    add("overflow",unit,[1e308]*3,[1e308]*3,[0.]*3,"overflow")
    lines=[" ".join(map(str,[name,*chain.from_iterable(p),*h,*a,*u])) for name,p,h,a,u,_ in cases]
    inp="\n".join(lines)+"\n";(out/"cases.txt").write_text(inp)
    r=subprocess.run([driver],input=inp,text=True,capture_output=True,check=True,timeout=120)
    (out/"native.csv").write_text(r.stdout);rows=list(csv.reader(r.stdout.splitlines()));assert len(rows)==len(cases)
    count=0;controls=0;maxerr=Decimal(0)
    with (out/"reference.csv").open("w",newline="") as fh,localcontext() as ctx:
        ctx.prec=110;wr=csv.writer(fh,lineterminator="\n");wr.writerow(["case","field","actual","reference","relative_error"])
        for case,row in zip(cases,rows):
            name,p,h,a,u,state=case;assert row[:2]==[name,state],(case,row)
            if state!="ok":controls+=1;continue
            ref=oracle(p,h,a,u);assert len(ref)==18 and len(row)==20
            for j,(actual,want) in enumerate(zip(row[2:],ref)):
                got=Decimal(actual);assert got.is_finite()
                # Near exact zero, error is absolute; otherwise relative.
                err=abs(got/want-1) if want else abs(got)
                assert err<=Decimal("2e-12"),(name,j,err,got,want)
                maxerr=max(maxerr,err);count+=1
                wr.writerow([name,j,actual,str(want),str(err)])
    summary=f"PASS exact_fraction_cases={len(cases)-controls} rejected_controls={controls} comparisons={count} max_relative_error={maxerr:.6e}\n"
    (out/"summary.txt").write_text(summary);print(summary,end="")
if __name__=="__main__":main()
