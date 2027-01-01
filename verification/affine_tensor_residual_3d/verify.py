#!/usr/bin/env python3
"""Independent Fraction Cartesian solves and high-precision simplex mass moments."""
import csv
from decimal import Decimal,localcontext
from fractions import Fraction as F
from itertools import combinations,chain
from pathlib import Path
import random,subprocess,sys

def d(q): return Decimal(q.numerator)/Decimal(q.denominator) if isinstance(q,F) else Decimal(q)
def vec(a):return [F(x) for x in a]
def sub(a,b):return [x-y for x,y in zip(a,b)]
def dot(a,b):return sum(x*y for x,y in zip(a,b))
def cross(a,b):return [a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]]
def det(a):return dot(a[0],cross(a[1],a[2]))
def solve(a,b):
    den=det(a)
    return [det([[b[i] if j==k else a[i][j] for j in range(3)] for i in range(3)])/den for k in range(3)]
def tensor(a):
    xx,yy,zz,xy,xz,yz=vec(a);return [[xx,xy,xz],[xy,yy,yz],[xz,yz,zz]]
def dist(a,b):return d(dot(sub(a,b),sub(a,b))).sqrt()
def mass(v,m,den):
    # Full mass matrix, with diagonal twice off-diagonal.
    return sum(v[i]*v[j]*m*(2 if i==j else 1)/den for i in range(len(v)) for j in range(len(v)))

def oracle(nodes,tets,u,data,neumann,robin):
    p=list(map(vec,nodes));u=list(map(F,u))
    face_owners={};q=[];out=[]
    for c,t in enumerate(tets):
        a=[sub(p[t[j]],p[t[0]]) for j in (1,2,3)]
        g=solve(a,[u[t[j]]-u[t[0]] for j in (1,2,3)])
        mats,src=data[c]
        f=[[-dot(row,g) for row in tensor(k)] for k in mats];q.append(f)
        # Independently solve the Cartesian gradient of each affine flux
        # component, then sum its matching derivative (no native tensor diff formula).
        divergence=sum(solve(a,[f[j][axis]-f[0][axis] for j in (1,2,3)])[axis] for axis in range(3))
        volume=abs(det(a))/6
        strong=d(mass([F(x)-divergence for x in src],volume,20)).sqrt()
        h=max(dist(p[i],p[j]) for i,j in combinations(t,2))
        out.append([d(divergence),strong,h*strong,Decimal(0),Decimal(0)])
        for i in range(4):
            face=tuple(sorted(j for k,j in enumerate(t) if k!=i))
            face_owners.setdefault(face,[]).append((c,t[i]))
    ext={}
    for f,v in neumann:ext[tuple(sorted(f))]=(1,{i:F(a) for i,a in zip(f,v)},F(0))
    for f,h,v in robin:ext[tuple(sorted(f))]=(2,{i:F(a) for i,a in zip(f,v)},F(h))
    face_rows=[]
    for f,owners in sorted(face_owners.items()):
        if len(owners)==1 and f not in ext:continue
        first,opp=owners[0];second=owners[1][0] if len(owners)==2 else 0
        a,b,c=[p[i] for i in f]
        normal=cross(sub(b,a),sub(c,a))
        if dot(normal,sub(p[opp],a))>0:normal=[-x for x in normal]
        length=d(dot(normal,normal)).sqrt()
        area=length/2
        h=max(dist(p[i],p[j]) for i,j in combinations(f,2))
        def q_at(c,i):return q[c][tets[c].index(i)]
        vals=[]
        for i in f:
            if len(owners)==2:
                # Unnormalized normal and exact rational flux difference.
                value=d(dot(sub(q_at(first,i),q_at(second,i)),normal))/length
                kind=0
            else:
                kind,values,hh=ext[f]
                prescribed=values[i] if kind==1 else hh*(u[i]-values[i])
                value=d(dot(q_at(first,i),normal))/length-d(prescribed)
            vals.append(value)
        sq=mass(vals,area,12)
        raw=sq.sqrt();ind=(h*sq).sqrt()
        if kind==0:
            out[first][3]+=ind*ind/2;out[second][3]+=ind*ind/2
        else:out[first][4]+=ind*ind
        face_rows.append([*f,kind,first,second,raw,ind])
    total=Decimal(0)
    for a in out:
        ss=a[2]*a[2]+a[3]+a[4];total+=ss
        a[3]=a[3].sqrt();a[4]=a[4].sqrt();a.append(ss.sqrt())
    return total.sqrt(),out,face_rows

def main():
    if len(sys.argv)!=3:raise SystemExit("verify.py driver NEW-out")
    driver=Path(sys.argv[1]).resolve();out=Path(sys.argv[2]);out.mkdir(parents=True,exist_ok=False)
    rng=random.Random(7713)
    unit=[[0.,0.,0.],[1.,0.,0.],[0.,1.,0.],[0.,0.,1.]]
    two=unit+[[0.,0.,-1.]]
    eye=[1.,1.,1.,0.,0.,0.]
    cases=[]
    def add(name,nodes,tets,u,data,n=(),r=(),state="ok"):cases.append((name,nodes,tets,u,data,list(n),list(r),state))
    # Two skewed conforming tetrahedra, independent local permutation,
    # discontinuous affine tensor materials, affine source and explicit mixed BCs.
    for i in range(80):
        s=2.**rng.randrange(-8,9);amp=10.**rng.choice([-120,-60,-10,0,10,60,120])
        ox,oy,oz=[rng.randrange(-10,11)*s for _ in range(3)]
        nodes=[[ox+s*(x+y/4),oy+s*(y-z/8),oz+s*(z+x/4)] for x,y,z in two]
        tets=[[0,1,2,3],[0,2,1,4]]
        for t in tets:rng.shuffle(t)
        u=[rng.randrange(-12,13)*amp*s for _ in nodes]
        data=[]
        for t in tets:
            mats=[[2+rng.randrange(0,8)/4,3+rng.randrange(0,8)/4,4+rng.randrange(0,8)/4,
                   rng.randrange(-2,3)/8,rng.randrange(-2,3)/8,rng.randrange(-2,3)/8] for _ in t]
            src=[rng.randrange(-12,13)*amp/s for _ in t];data.append((mats,src))
        n=[([3,0,1],[amp*rng.randrange(-6,7) for _ in range(3)])]
        r=[([4,2,0],rng.choice([0.,.5,2.]),[amp*s*rng.randrange(-6,7) for _ in range(3)])]
        add(f"mixed{i}",nodes,tets,u,data,n,r)
    zero=[0.]*4
    # Manufactured affine material: exact divergence −1 and f=−1, no selected natural faces.
    add("zero_manufactured",unit,[[0,1,2,3]],[0.,1.,0.,0.],[([[1+p[0],1.,1.,0.,0.,0.] for p in unit],[-1.]*4)])
    add("constant_big_flux",unit,[[0,1,2,3]],[0.,1e-100,0.,0.],[([[1e300,1e300,1e300,0.,0.,0.]]*4,[1e-200]*4)])
    add("big_offset",unit,[[0,1,2,3]],[1e308]*4,[([eye]*4,zero)])
    add("bad_tensor",unit,[[0,1,2,3]],zero,[([[1.,1.,1.,1.1,0.,0.]]*4,zero)],state="invalid")
    add("duplicate_face",unit,[[0,1,2,3]],zero,[([eye]*4,zero)],[([0,1,2],[0.]*3),([2,1,0],[0.]*3)],state="invalid")
    add("internal_face",two,[[0,1,2,3],[0,2,1,4]],[0.]*5,[([eye]*4,zero)]*2,[([0,1,2],[0.]*3)],state="invalid")
    add("negative_robin",unit,[[0,1,2,3]],zero,[([eye]*4,zero)],r=[([0,1,2],-1,[0.]*3)],state="invalid")
    add("overflow",unit,[[0,1,2,3]],[0.,1e308,0.,0.],[([[1e308,1e308,1e308,0.,0.,0.]]*4,zero)],[([0,2,3],[0.]*3)],state="overflow")
    lines=[]
    for name,nodes,tets,u,data,n,r,state in cases:
        vals=[name,len(nodes),len(tets),len(n),len(r),*chain.from_iterable(nodes),*chain.from_iterable(tets),*u]
        for mat,src in data:vals.extend(chain.from_iterable(mat));vals.extend(src)
        for ids,v in n:vals.extend(ids);vals.extend(v)
        for ids,h,v in r:vals.extend(ids);vals.append(h);vals.extend(v)
        lines.append(" ".join(map(str,vals)))
    inp="\n".join(lines)+"\n";(out/"cases.txt").write_text(inp)
    r=subprocess.run([driver],input=inp,text=True,capture_output=True,check=True,timeout=120)
    (out/"native.csv").write_text(r.stdout)
    rows={}
    for line in csv.reader(r.stdout.splitlines()):rows.setdefault(line[0],[]).append(line)
    comparisons=0;controls=0;maxerr=Decimal(0)
    with (out/"reference.csv").open("w",newline="") as fh, localcontext() as context:
        context.prec=110;wr=csv.writer(fh,lineterminator="\n");wr.writerow(["case","location","field","actual","reference","relative_error"])
        def compare(name,loc,field,actual,expected):
            nonlocal comparisons,maxerr
            x=Decimal(actual);assert x.is_finite()
            err=abs(x/expected-1) if expected else abs(x)
            assert err<=Decimal("2e-12"),(name,loc,field,err,x,expected)
            maxerr=max(maxerr,err);comparisons+=1;wr.writerow([name,loc,field,actual,str(expected),str(err)])
        for name,nodes,tets,u,data,n,r,state in cases:
            a=rows[name];assert a[0][:2]==[name,state],(name,a[0],state)
            if state!="ok":controls+=1;assert len(a)==1;continue
            total,cell,faces=oracle(nodes,tets,u,data,n,r)
            assert len(a)==1+len(cell)+len(faces)
            compare(name,"global",0,a[0][2],total)
            for i,v in enumerate(cell):
                row=a[i+1];assert row[1]=="cell" and int(row[2])==i
                for j,y in enumerate(v):compare(name,f"cell{i}",j,row[3+j],y)
            for i,v in enumerate(faces):
                row=a[1+len(cell)+i];assert row[1]=="face" and [int(x) for x in row[2:8]]==v[:6]
                for j,y in enumerate(v[6:]):compare(name,f"face{i}",j,row[8+j],y)
    summary=f"PASS exact_fraction_cases={len(cases)-controls} rejected_controls={controls} comparisons={comparisons} max_relative_error={maxerr:.6e}\n"
    (out/"summary.txt").write_text(summary);print(summary,end="")
if __name__=="__main__":main()
