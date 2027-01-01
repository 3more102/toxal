#!/usr/bin/env python3
"""Independent exact rational monomial expansion and simplex integration."""
import csv
from decimal import Decimal, localcontext
from fractions import Fraction as F
from itertools import chain,permutations
from math import factorial
from pathlib import Path
import random
import subprocess
import sys

ZERO=(0,0,0)
def const(x):return {ZERO:F(x)}
def add(a,b):
    r=a.copy()
    for k,v in b.items():r[k]=r.get(k,F(0))+v
    return {k:v for k,v in r.items() if v}
def scale(a,x):return {k:v*x for k,v in a.items() if v*x}
def mul(a,b):
    r={}
    for i,x in a.items():
        for j,y in b.items():
            k=tuple(p+q for p,q in zip(i,j))
            r[k]=r.get(k,F(0))+x*y
    return {k:v for k,v in r.items() if v}
def linear(a,lam):
    r={}
    for i,x in enumerate(a):r=add(r,scale(lam[i],x))
    return r
def det(a):
    x,y,z=a
    return x[0]*(y[1]*z[2]-y[2]*z[1])-x[1]*(y[0]*z[2]-y[2]*z[0])+x[2]*(y[0]*z[1]-y[1]*z[0])
def solve(a,b):
    den=det(a);return [det([[b[i] if j==d else a[i][j] for j in range(3)] for i in range(3)])/den for d in range(3)]
def oracle(nodes,order,u,q,f,k):
    p=[[F(x) for x in nodes[i]] for i in order]
    u=[F(u[i]) for i in order];q=[[F(x) for x in q[i]] for i in order];f=[F(f[i]) for i in order]
    edges=[[p[i][j]-p[0][j] for j in range(3)] for i in (1,2,3)]
    # Cramer's-rule Cartesian gradient, independent of native cofactor expansion.
    g=solve(edges,[u[i]-u[0] for i in (1,2,3)])
    xx,yy,zz,xy,xz,yz=map(F,k);K=[[xx,xy,xz],[xy,yy,yz],[xz,yz,zz]]
    inv=[solve(K,[F(i==j) for i in range(3)]) for j in range(3)]
    kg=[sum(K[i][j]*g[j] for j in range(3)) for i in range(3)]
    # Original polynomial in r,s,t; not the native Bernstein coefficients.
    lam=[{ZERO:F(1),(1,0,0):F(-1),(0,1,0):F(-1),(0,0,1):F(-1)},
         {(1,0,0):F(1)},{(0,1,0):F(1)},{(0,0,1):F(1)}]
    fp=linear(f,lam);fields=[]
    for j in range(3):
        x=linear([row[j] for row in p],lam)
        xf=linear([p[i][j]*f[i] for i in range(4)],lam)
        v=add(linear([row[j] for row in q],lam),const(kg[j]))
        # 1/4 (x f - interpolant(x_i f_i)); translation and source offsets cancel.
        v=add(v,scale(add(mul(x,fp),scale(xf,-1)),F(1,4)))
        fields.append(v)
    sq={}
    for i in range(3):
        for j in range(3):sq=add(sq,scale(mul(fields[i],fields[j]),inv[j][i]))
    # Exact integral over reference tetra: alpha! / (|alpha|+3)!.
    integral=abs(det(edges))*sum(v*F(factorial(a[0])*factorial(a[1])*factorial(a[2]),factorial(sum(a)+3)) for a,v in sq.items())
    assert integral>=0
    with localcontext() as c:
        c.prec=110
        return (Decimal(integral.numerator)/Decimal(integral.denominator)).sqrt()

def main():
    if len(sys.argv)!=3:raise SystemExit("verify.py driver NEW-out")
    driver=Path(sys.argv[1]).resolve();out=Path(sys.argv[2]);out.mkdir(parents=True,exist_ok=False)
    rng=random.Random(7309)
    unit=[[0.,0.,0.],[1.,0.,0.],[0.,1.,0.],[0.,0.,1.]];order=[0,1,2,3]
    zero=[0.]*4;qzero=[[0.,0.,0.]]*4;eye=[1.,1.,1.,0.,0.,0.]
    k=[2.,3.,5.,.25,-.5,.5]
    cases=[]
    def add(name,nodes,perm,u,q,f,k,expected="ok",mismatch=0):
        cases.append((name,nodes,perm,u,q,f,k,mismatch,expected))
    for i,p in enumerate(permutations(order)):
        add(f"perm{i}",unit,p,[3.,-4.,5.,2.],[[1.,2.,3.],[-4.,5.,6.],[7.,8.,-9.],[2.,-3.,1.]],[1.,2.,-4.,8.],k)
    for i in range(96):
        scale0=2.**rng.randrange(-16,17);amp=10.**rng.choice([-150,-80,-10,0,10,80,150])
        x,y,z=[rng.randrange(-10,11)*scale0 for _ in range(3)]
        nodes=[[x,y,z],[x+scale0,y,z],[x+scale0/4,y+2*scale0,z],[x-scale0/8,y+scale0/2,z+scale0/2]]
        p=order.copy();rng.shuffle(p)
        u=[rng.randrange(-12,13)*amp*scale0 for _ in range(4)]
        q=[[rng.randrange(-12,13)*amp for _ in range(3)] for _ in range(4)]
        f=[rng.randrange(-12,13)*amp/scale0 for _ in range(4)]
        add(f"sweep{i}",nodes,p,u,q,f,k)
    add("quadratic",unit,order,zero,qzero,[0.,4.,0.,0.],eye)
    add("zero_constitutive",unit,order,[0.,1.,-2.,3.],[[0.,3.5,-10.]]*4,zero,[2.,3.,4.,.25,-.5,.75])
    for i,common in enumerate([1e300,1e308,-1e308]):
        add(f"offset{i}",unit,order,[common]*4,[[1.,-2.,3.]]*4,[common]*4,eye)
    for i,x in enumerate([1e-300,1e-150,1e150,1e300]):
        add(f"scale{i}",unit,order,zero,[[x,0.,0.]]*4,zero,[x,x,x,0.,0.,0.])
    add("contrast",unit,order,zero,[[1e150,1e-150,1.]]*4,zero,[1e300,1e-300,1.,0.,0.,0.])
    add("bad_geometry",unit,[0,1,2,2],zero,qzero,zero,eye,"invalid")
    add("bad_tensor",unit,order,zero,qzero,zero,[1.,1.,1.,1.1,0.,0.],"invalid")
    add("bad_order",unit,order,zero,qzero,zero,eye,"invalid",1)
    add("overflow",unit,order,zero,[[1e308,0.,0.]]*4,zero,[1e-308,1e-308,1e-308,0.,0.,0.],"overflow")
    lines=[" ".join(map(str,[name,*chain.from_iterable(nodes),*p,*u,*chain.from_iterable(q),*f,*k,mismatch]))
           for name,nodes,p,u,q,f,k,mismatch,_ in cases]
    data="\n".join(lines)+"\n";(out/"cases.txt").write_text(data)
    r=subprocess.run([driver],input=data,text=True,capture_output=True,check=True,timeout=120)
    (out/"native.csv").write_text(r.stdout)
    rows=list(csv.reader(r.stdout.splitlines()));assert len(rows)==len(cases)
    comparisons=0;controls=0;max_error=Decimal(0)
    with (out/"reference.csv").open("w",newline="") as fh:
        wr=csv.writer(fh,lineterminator="\n");wr.writerow(["case","output","actual","reference","relative_error"])
        for case,row in zip(cases,rows):
            name,nodes,p,u,q,f,k,mismatch,state=case
            assert row[:2]==[name,state],(case,row)
            if state!="ok":controls+=1;continue
            ref=oracle(nodes,p,u,q,f,k);assert len(row)==5
            for i in range(3):
                actual=Decimal(row[2+i]);assert actual.is_finite() and actual>=0
                with localcontext() as c:
                    c.prec=110
                    err=abs(actual/ref-1) if ref else abs(actual)
                assert err<=Decimal("2e-12"),(name,i,err,actual,ref)
                max_error=max(max_error,err);comparisons+=1
                wr.writerow([name,i,row[2+i],str(ref),str(err)])
    summary=f"PASS exact_fraction_cases={len(cases)-controls} rejected_controls={controls} comparisons={comparisons} max_relative_error={max_error:.6e}\n"
    (out/"summary.txt").write_text(summary);print(summary,end="")
if __name__=="__main__":main()
