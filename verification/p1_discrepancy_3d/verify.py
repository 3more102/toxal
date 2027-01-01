#!/usr/bin/env python3
"""Independent exact binary64-rational reference for a single affine tetra."""
import csv
from decimal import Decimal, localcontext
from fractions import Fraction as F
import itertools
import math
from pathlib import Path
import random
import subprocess
import sys

def diff(a,b): return [x-y for x,y in zip(a,b)]
def det(m):
    a,b,c=m
    return a[0]*(b[1]*c[2]-b[2]*c[1])-a[1]*(b[0]*c[2]-b[2]*c[0])+a[2]*(b[0]*c[1]-b[1]*c[0])
def rational_sqrt(q):
    if q<0: raise AssertionError("negative exact norm square")
    with localcontext() as c:
        c.prec=100
        return (Decimal(q.numerator)/Decimal(q.denominator)).sqrt()
def oracle(nodes,order,u,v,rho,k):
    # Solve Cartesian affine coefficients by exact Cramer's rule on a row
    # edge matrix, while the native code uses cofactor-vector integration.
    p=[[F(x) for x in nodes[i]] for i in order]; d=[F(u[i])-F(v[i]) for i in order]
    a=[diff(p[i],p[0]) for i in (1,2,3)]
    denom=det(a); volume=abs(denom)/6
    b=diff(d[1:],[d[0]]*3)
    g=[]
    for j in range(3):
        repl=[[b[i] if j==q else a[i][q] for q in range(3)] for i in range(3)]
        g.append(det(repl)/denom)
    # Independent consistent mass matrix: integrate each Ni*Nj monomial.
    mass=sum(d[i]*d[j]*(2 if i==j else 1)*volume/20 for i in range(4) for j in range(4))
    grad=volume*sum(x*x for x in g)
    xx,yy,zz,xy,xz,yz=map(F,k); mat=[[xx,xy,xz],[xy,yy,yz],[xz,yz,zz]]
    energy=volume*sum(g[i]*mat[i][j]*g[j] for i in range(3) for j in range(3))
    return [rational_sqrt(q) for q in (mass,F(rho)*mass,grad,energy)]

def main():
    if len(sys.argv)!=3: raise SystemExit("usage: verify.py native-driver NEW-output-dir")
    driver=Path(sys.argv[1]).resolve(); out=Path(sys.argv[2]);out.mkdir(parents=True,exist_ok=False)
    rng=random.Random(731); unit=[[0.,0.,0.],[1.,0.,0.],[0.,1.,0.],[0.,0.,1.]]
    identity=(1.,1.,1.,0.,0.,0.); zero=[0.]*4
    cases=[]
    def add(name,nodes,order,u,v,rho,k,valid="ok"):
        cases.append((name,nodes,order,u,v,rho,k,valid))
    for j,order in enumerate(itertools.permutations(range(4))):
        add(f"perm{j}",unit,order,[17.,-5.,3.,1.],[2.,1.,-4.,7.],3.,(2.,3.,4.,.25,-.5,.75))
    # Exact binary-rational sheared tetra, translated and scaled; amplitudes
    # span 600 decades, but expected norms remain representable.
    for i in range(120):
        scale=2.**rng.randrange(-12,13); amp=10.**rng.choice([-250,-100,-10,0,10,100,250])
        x,y,z=[rng.randrange(-10,11)*scale for _ in range(3)]
        nodes=[[x,y,z],[x+scale,y,z],[x+scale/4,y+2*scale,z],
               [x-scale/8,y+scale/2,z+scale/2]]
        order=list(range(4));rng.shuffle(order)
        u=[rng.randrange(-20,21)*amp for _ in range(4)]
        v=[rng.randrange(-20,21)*amp for _ in range(4)]
        rho=10.**rng.choice([-40,-10,0,10,40])
        k=(2.,3.,4.,.25,-.5,.75)
        add(f"sweep{i}",nodes,order,u,v,rho,k)
    for i,amp in enumerate([1e-300,1e-280,1.,1e280,1e300]):
        add(f"scale{i}",unit,(0,1,2,3),[0.,amp,-2*amp,3*amp],zero,1.,identity)
    for i,common in enumerate([1e150,1e300,1e308,-1e308]):
        add(f"offset{i}",unit,(0,1,2,3),[common]*4,[0.,1.,-2.,3.],1.,identity)
    add("opposite",unit,(0,1,2,3),[1e308]*4,[-1e308]*4,1.,identity)
    add("contrast",unit,(0,1,2,3),[0.,1e-150,1e150,1.],zero,1.,(1e300,1e-300,1.,0.,0.,0.))
    add("zero",unit,(0,1,2,3),[1e308]*4,[1e308]*4,1.,identity)
    add("bad-weight",unit,(0,1,2,3),zero,zero,0.,identity,"invalid")
    add("bad-tensor",unit,(0,1,2,3),zero,zero,1.,(1.,1.,1.,1.1,0.,0.),"invalid")
    add("bad-cell",unit,(0,1,2,2),zero,zero,1.,identity,"invalid")
    add("overflow",unit,(0,1,2,3),[1e308]*4,zero,1e308,identity,"overflow")
    lines=[]
    for name,nodes,order,u,v,rho,k,_ in cases:
        lines.append(" ".join(map(str,[name,*itertools.chain.from_iterable(nodes),*order,*u,*v,rho,*k])))
    inp="\n".join(lines)+"\n"; (out/"cases.txt").write_text(inp)
    proc=subprocess.run([driver],input=inp,text=True,capture_output=True,check=True,timeout=120)
    (out/"native.csv").write_text(proc.stdout)
    rows=list(csv.reader(proc.stdout.splitlines()))
    assert len(rows)==len(cases)
    maxima=[Decimal(0)]*4; comparisons=0; controls=0
    with (out/"reference.csv").open("w",newline="") as f:
        writer=csv.writer(f,lineterminator="\n")
        writer.writerow(["case","output","native","reference","relative_error"])
        for case,row in zip(cases,rows):
            name,nodes,order,u,v,rho,k,expected=case
            assert row[:2]==[name,expected],(case,row)
            if expected!="ok":
                controls+=1;continue
            ref=oracle(nodes,order,u,v,rho,k)
            assert len(row)==10
            for i in range(8):
                actual=Decimal(row[2+i]); target=ref[i%4]
                assert actual.is_finite() and actual>=0
                with localcontext() as c:
                    c.prec=100
                    error=abs(actual/target-1) if target else abs(actual)
                assert error<=Decimal("2e-12"),(name,i,error,actual,target)
                maxima[i%4]=max(maxima[i%4],error);comparisons+=1
                writer.writerow([name,i,row[2+i],str(target),str(error)])
    summary=f"PASS exact_fraction_cases={len(cases)-controls} rejected_controls={controls} comparisons={comparisons}\n"
    for name,m in zip(["l2","weighted_l2","gradient_l2","conductivity_energy"],maxima):
        summary+=f"{name}_max_relative_error={m:.6e}\n"
    (out/"summary.txt").write_text(summary);print(summary,end="")
if __name__=="__main__":main()
