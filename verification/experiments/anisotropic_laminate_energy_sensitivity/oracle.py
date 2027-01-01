from fractions import Fraction as F
from collections import defaultdict
import csv,sys,math
from pathlib import Path
p=Path(sys.argv[1])
def rows(n):return list(csv.DictReader((p/n).open()))
def exact(x):return F.from_float(float(x))
def solve(a,b):
    # Independent exact rational pivoted Gaussian elimination of the normal
    # flux constraints + global mean constraint. No Schur homogenization formula.
    n=len(a);m=[list(a[i])+[b[i]] for i in range(n)]
    for k in range(n):
        j=next(j for j in range(k,n) if m[j][k]);m[k],m[j]=m[j],m[k]
        d=m[k][k];m[k]=[x/d for x in m[k]]
        for j in range(n):
            if j==k:continue
            d=m[j][k]
            if d:m[j]=[x-d*y for x,y in zip(m[j],m[k])]
    return [r[-1] for r in m]
def mat(v):
    x,y,z,a,b,c=v
    return [[x,a,b],[a,y,c],[b,c,z]]
def dot(a,b):return sum(x*y for x,y in zip(a,b))
def mv(a,b):return [dot(x,b) for x in a]
inputs=defaultdict(list);outputs=defaultdict(list)
for r in rows('phases.csv'):inputs[int(r['case'])].append(r)
for r in rows('derivatives.csv'):outputs[int(r['case'])].append(r)
cases=rows('cases.csv');counts=0;valid=0;bad=0;worst=0.;w_abs=0.;identity=0;tangent=0;report=[]
for r in cases:
    i=int(r['case']);n=int(r['normal']);g=[exact(r[k])for k in ('gx','gy','gz')];data=inputs[i];N=len(data)
    K=[mat([exact(v[k]) for k in ('xx','yy','zz','xy','xz','yz')])for v in data]
    w=[exact(v['w'])for v in data];total=sum(w);f=[x/total for x in w]
    a=[[F(0)]*(N+1)for _ in range(N+1)];rhs=[F(0)]*(N+1)
    for j,k in enumerate(K):
        a[j][j]=k[n][n];a[j][-1]=F(-1)
        rhs[j]=-sum(k[n][t]*g[t]for t in range(3)if t!=n)
        a[-1][j]=f[j]
    rhs[-1]=g[n]
    sol=solve(a,rhs);q=sol[-1]
    G=[list(g)for _ in range(N)]
    for j in range(N):G[j][n]=sol[j]
    E=[dot(v,mv(k,v)) for k,v in zip(K,G)];energy=dot(f,E)
    H=[e-2*q*v[n]for e,v in zip(E,G)];mean=dot(f,H)
    h=[v-mean for v in H];rel=[u*v for u,v in zip(h,f)]
    assert sum(rel)==0 and dot(f,h)==0;identity+=2
    D=[[wz*v[0]**2,wz*v[1]**2,wz*v[2]**2,2*wz*v[0]*v[1],2*wz*v[0]*v[2],2*wz*v[1]*v[2]] for wz,v in zip(f,G)]
    # Euler identity in each phase tensor and common scale invariance.
    for j in range(N):
        v=data[j];v6=[exact(v[k]) for k in ('xx','yy','zz','xy','xz','yz')]
        assert dot(v6,D[j])==f[j]*E[j];identity+=1
    # Differentiate the independent KKT linear system, not the envelope formula.
    # This tests the full directional energy derivative including implicit local
    # field variation, and covers zero-weight insertion with an exact tangent.
    slots=[(0,0),(1,1),(2,2),(0,1),(0,2),(1,2)]
    for j in range(N):
        for key,(u,v) in enumerate(slots):
            dk=[[F(0)]*3 for _ in range(3)];dk[u][v]=dk[v][u]=F(1)
            drhs=[F(0)]*(N+1);drhs[j]=-dot(dk[n],G[j])
            dg=solve(a,drhs)
            direct=f[j]*dot(G[j],mv(dk,G[j]))
            implicit=sum(2*f[k]*q*dg[k]for k in range(N))
            assert direct+implicit==D[j][key];tangent+=1
        for factor,expected in ((F(1),h[j]),(f[j],rel[j])):
            df=[factor*(F(k==j)-f[k])for k in range(N)]
            drhs=[F(0)]*(N+1);drhs[-1]=-dot(df,[z[n]for z in G])
            dg=solve(a,drhs)
            assert dot(df,E)+sum(2*f[k]*q*dg[k]for k in range(N))==expected
            tangent+=1
    if int(r['status']):
        assert not outputs[i];bad+=1;continue
    valid+=1;assert len(outputs[i])==N
    # Componentwise relative error, with scale-relative absolute allowance for
    # exact-zero fields and cancellation near a true zero. No interval claim.
    local=0.
    def compare(native,reference,scale):
        global counts,worst,w_abs,local
        x=exact(native);err=abs(x-reference);den=max(abs(reference),abs(scale)*F(1,10**12),F(1,10**350))
        e=float(err/den);assert e<3e-7,(i,native,float(reference),e)
        worst=max(worst,e);local=max(local,e);counts+=1
        if abs(scale)<=1:w_abs=max(w_abs,float(err))
    compare(r['energy'],energy,energy)
    hs=max(map(abs,H),default=F(0));ds=max((abs(d)for row in D for d in row),default=F(0))
    for j,row in enumerate(outputs[i]):
        assert int(row['phase'])==j
        for key,d in zip(('dxx','dyy','dzz','dxy','dxz','dyz'),D[j]):compare(row[key],d,ds)
        compare(row['insertion'],h[j],hs);compare(row['relative_weight'],rel[j],hs)
    report.append([i,N,float(energy),local])
with (p/'independent.csv').open('w',newline='')as f:
    wr=csv.writer(f,lineterminator='\n');wr.writerow(['case','phases','reference_energy','max_scaled_error']);wr.writerows(report)
assert len(cases)==144 and valid>=140
print('exact KKT cases',len(cases),'resolved',valid,'withheld',bad,'exact component comparisons',counts,'exact algebraic identities',identity,'independently differentiated KKT tangent comparisons',tangent,'max scaled error',worst,'max absolute error for scale <= 1',w_abs)
