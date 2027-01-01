#!/usr/bin/env python3
"""Independent exact-rational P1 volume/Robin assembly and sparse reference."""
import csv
from collections import defaultdict
from fractions import Fraction as F
from itertools import product
from math import factorial
from pathlib import Path
import sys
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve

def dot(a,b):return sum(x*y for x,y in zip(a,b))
def cross(a,b):return [a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]]
def sub(a,b):return [x-y for x,y in zip(a,b)]
def det(a):return dot(a[0],cross(a[1],a[2]))
def solve3(a,b):
    den=det(a);return [det([[b[i] if j==k else a[i][j] for j in range(3)] for i in range(3)])/den for k in range(3)]
def exact_solve(rows,rhs):
    n=len(rhs);a=[[rows[i].get(j,F(0)) for j in range(n)]+[rhs[i]] for i in range(n)]
    for k in range(n):
        p=next(i for i in range(k,n) if a[i][k]);a[k],a[p]=a[p],a[k]
        pivot=a[k][k];a[k]=[x/pivot for x in a[k]]
        for i in range(k+1,n):
            v=a[i][k]
            if v:a[i]=[x-v*y for x,y in zip(a[i],a[k])]
    x=[F(0)]*n
    for i in range(n-1,-1,-1):x[i]=a[i][-1]-sum(a[i][j]*x[j] for j in range(i+1,n))
    return x
def sparse_solve(rows,rhs):
    rr=[];cc=[];vv=[]
    for i,row in enumerate(rows):
        for j,x in row.items():
            if x:rr.append(i);cc.append(j);vv.append(float(x))
    return spsolve(coo_matrix((vv,(rr,cc)),shape=(len(rhs),len(rhs))).tocsr(),np.array(list(map(float,rhs))))
def matvec(rows,x):return [sum(v*x[j] for j,v in row.items()) for row in rows]
def copy_rows(rows):return [defaultdict(F,r) for r in rows]
def value(p):return 1+p[0]+2*p[1]-p[2]
def h(p):return 1+p[0]+2*p[1]
def ambient(p):return 2-p[0]+p[1]+p[2]
def moment(i,j,k):
    ex=[0]*3
    for a in (i,j,k):ex[a]+=1
    return F(factorial(ex[0])*factorial(ex[1])*factorial(ex[2]),60)

def main():
    if len(sys.argv)!=2:raise SystemExit("verify.py output-dir")
    path=Path(sys.argv[1])
    def read(name):
        groups=defaultdict(list)
        for row in csv.DictReader((path/name).open()):groups[int(row["n"])].append(row)
        return groups
    node_data=read("nodes.csv");cell_data=read("cells.csv");face_data=read("faces.csv")
    comp=0;max_load=0.;max_solution=0.;max_residual=0.;max_small_exact=0.
    errors=[]
    with (path/"independent-nodes.csv").open("w",newline="") as fh,(path/"independent-summary.csv").open("w",newline="") as sh:
        w=csv.writer(fh,lineterminator="\n");s=csv.writer(sh,lineterminator="\n")
        w.writerow(["n","node","exact_load","exact_high","independent_low","independent_high","native_low_error_vs_reference","native_high_error_vs_reference"])
        s.writerow(["n","nodes","independent_low_bias","native_low_max_error","native_high_max_error","max_native_load_error","max_native_exact_matrix_residual","small_exact_solve_error"])
        for n,nn in sorted(node_data.items()):
            assert [int(r["node"]) for r in nn]==list(range(len(nn)))
            xyz=[[F(r[k]) for k in ("x","y","z")] for r in nn];u=list(map(value,xyz))
            nnodes=len(nn);K=[defaultdict(F) for _ in nn]
            for row in cell_data[n]:
                ids=[int(row[f"n{i}"]) for i in range(4)]
                edges=[sub(xyz[ids[i]],xyz[ids[0]]) for i in (1,2,3)]
                vol=abs(det(edges))/6
                grads=[solve3(edges,[F(i==j) for i in range(1,4)]) for j in range(4)]
                # P1 gradient of lambda0 = -sum of gradients 1..3
                grads[0]=[-sum(grads[k][j] for k in (1,2,3)) for j in range(3)]
                for i,j in product(range(4),repeat=2):K[ids[i]][ids[j]]+=vol*dot(grads[i],grads[j])
            ah=copy_rows(K);al=copy_rows(K);bh=[F(0)]*nnodes;bl=bh.copy()
            for row in face_data[n]:
                ids=[int(row[f"n{i}"]) for i in range(3)]
                p=[xyz[i] for i in ids]
                cn=cross(sub(p[1],p[0]),sub(p[2],p[0]));assert sum(x!=0 for x in cn)==1
                area=sum(abs(x) for x in cn)/2
                hv=[h(x) for x in p];av=[ambient(x) for x in p]
                for i,j in product(range(3),repeat=2):
                    m=area*sum(hv[k]*moment(i,j,k) for k in range(3));ah[ids[i]][ids[j]]+=m;bh[ids[i]]+=m*av[j]
                # Exact algebraic representation of the legacy three-point rule.
                for k in range(3):
                    q=[F(2,3) if i==k else F(1,6) for i in range(3)]
                    transfer=dot(hv,q);amb=dot(av,q);weight=area/3
                    for i in range(3):
                        bl[ids[i]]+=transfer*amb*q[i]*weight
                        for j in range(3):al[ids[i]][ids[j]]+=transfer*q[i]*q[j]*weight
            load=[x-y for x,y in zip(matvec(ah,u),bh)]
            rh=[x+y for x,y in zip(load,bh)];rl=[x+y for x,y in zip(load,bl)]
            # Independent numerical sparse solve at every size.
            hi=sparse_solve(ah,rh);lo=sparse_solve(al,rl);target=np.array(list(map(float,u)))
            assert np.max(np.abs(hi-target))<2e-12
            small=0.
            if n<=2:
                low_exact=exact_solve(al,rl);high_exact=exact_solve(ah,rh);assert high_exact==u
                small=max(abs(float(x)-y) for x,y in zip(low_exact,lo));assert small<2e-12
                max_small_exact=max(max_small_exact,small)
            mr=0.;ml=0.;me=0.;mh=0.
            native={mode:[F(float(r[mode])) for r in nn] for mode in ("degree2_csr","degree4_csr","degree2_mf","degree4_mf")}
            for mode,x in native.items():
                aa,rr=(al,rl) if "degree2" in mode else (ah,rh)
                res=max(abs(float(a-b)) for a,b in zip(matvec(aa,x),rr))
                assert res<2e-10,(n,mode,res);mr=max(mr,res);comp+=len(x)
            for i,row in enumerate(nn):
                lerr=abs(float(row["load"])-float(load[i]));assert lerr<2e-13;ml=max(ml,lerr);comp+=1
                e2=max(abs(float(row["degree2_csr"])-lo[i]),abs(float(row["degree2_mf"])-lo[i]))
                e4=max(abs(float(row["degree4_csr"])-float(u[i])),abs(float(row["degree4_mf"])-float(u[i])))
                assert e2<1e-9 and e4<1e-9,(n,i,e2,e4)
                comp+=4;me=max(me,e2);mh=max(mh,e4)
                w.writerow([n,i,str(load[i]),str(u[i]),format(lo[i],".17g"),format(hi[i],".17g"),format(e2,".17g"),format(e4,".17g")])
            bias=float(np.max(np.abs(lo-target)));errors.append(bias)
            s.writerow([n,nnodes,format(bias,".17g"),format(me,".17g"),format(mh,".17g"),format(ml,".17g"),format(mr,".17g"),format(small,".17g")])
            max_load=max(max_load,ml);max_solution=max(max_solution,me,mh);max_residual=max(max_residual,mr)
        assert all(x>y for x,y in zip(errors,errors[1:])),errors
    summary=(f"PASS meshes={len(node_data)} nodes={sum(map(len,node_data.values()))} exact_and_sparse_comparisons={comp} "
             f"max_load_error={max_load:.6e} max_solution_error={max_solution:.6e} max_exact_residual={max_residual:.6e} "
             f"max_small_exact_vs_sparse={max_small_exact:.6e} low_bias_1={errors[0]:.6e} low_bias_final={errors[-1]:.6e}\n")
    (path/"independent-summary.txt").write_text(summary);print(summary,end="")
if __name__=="__main__":main()
