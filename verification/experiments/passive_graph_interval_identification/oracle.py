from fractions import Fraction as F
import csv,sys
import numpy as np
from scipy.optimize import linprog
def ff(v):return F.from_float(float(v))
cases=cuts=boxes=partial=contradictions=unresolved_infeasible=truth=lp_bounds=witnesses=witness_rows=0
max_reduction=0.;max_lp_outside=0.;statuses={}
def verify(rows):
    global cases,cuts,boxes,partial,contradictions,unresolved_infeasible,truth,lp_bounds,witnesses,witness_rows,max_reduction,max_lp_outside
    n,top,mode,scale,status,checks,sweeps,bad,cutcount,witness=rows[0][1:];n=int(n);status=int(status);sf=ff(scale);mode=int(mode)
    es=[z for z in rows if z[0]=='edge'];ss=[z for z in rows if z[0]=='sink'];obs=[z for z in rows if z[0]=='obs'];prior=[z for z in rows if z[0]=='prior'];k=len(prior);m=len(obs)
    x=[[F(0)]*n for _ in range(m//n)];q=[None]*m
    for z in obs:
        j,i=int(z[1]),int(z[2]);x[j][i]=ff(z[3])/sf;q[j*n+i]=[ff(z[4])/sf,ff(z[5])/sf]
    a=[[F(0)]*k for _ in range(m)]
    for t,v in enumerate(x):
        for j,z in enumerate(es):
            i,h=int(z[1]),int(z[2]);a[t*n+i][j]=v[i]-v[h];a[t*n+h][j]=v[h]-v[i]
        for j,z in enumerate(ss):i=int(z[1]);a[t*n+i][len(es)+j]=v[i]
    bounds=[list(map(ff,z[2:4])) for z in prior];initial=[z[:] for z in bounds]
    def impossible(i):
        lo=sum(min(v*b[0],v*b[1]) for v,b in zip(a[i],bounds))
        hi=sum(max(v*b[0],v*b[1]) for v,b in zip(a[i],bounds))
        return lo>q[i][1] or hi<q[i][0]
    ccount=0
    for z in rows:
        if z[0]!='cut':continue
        i,j,raise_=map(int,z[1:4]);v=ff(z[4]);old=bounds[j][:]
        assert old[0]<v<old[1]
        bounds[j][1 if raise_ else 0]=v
        assert impossible(i)
        bounds[j]=old;bounds[j][0 if raise_ else 1]=v;cuts+=1;ccount+=1
    assert ccount==int(cutcount)
    ad=np.array(a,dtype=float);qq=np.array(q,dtype=float)
    aub=np.vstack([ad,-ad]);bub=np.r_[qq[:,1],-qq[:,0]]
    initial_d=np.array(initial,dtype=float)
    feasibility=linprog(np.zeros(k),A_ub=aub,b_ub=bub,bounds=initial_d,method='highs')
    if status==1:
        assert impossible(int(bad)) and feasibility.status==2 and all(len(z)==4 for z in prior);contradictions+=1
    else:
        assert status in (0,2) and all(len(z)>=6 for z in prior)
        native=[list(map(ff,z[4:6])) for z in prior];assert native==bounds
        boxes+=1;partial+=status==2
        if not feasibility.success:
            assert feasibility.status==2;unresolved_infeasible+=1
        else:
            known=[ff(z[3]) for z in es]+[ff(z[2]) for z in ss]
            assert all(lo<=v<=hi for v,(lo,hi) in zip(known,bounds));truth+=k
            for j in range(k):
                obj=np.zeros(k);obj[j]=1
                l=linprog(obj,A_ub=aub,b_ub=bub,bounds=initial_d,method='highs')
                h=linprog(-obj,A_ub=aub,b_ub=bub,bounds=initial_d,method='highs')
                assert l.success and h.success
                err=max(0.,float(bounds[j][0])-l.fun,-h.fun-float(bounds[j][1]));max_lp_outside=max(max_lp_outside,err);assert err<1e-8;lp_bounds+=2
            max_reduction=max(max_reduction,max(float(1-(hi-lo)/(old[1]-old[0])) for(lo,hi),old in zip(bounds,initial)))
        if int(witness):
            assert int(witness)==k;point=[ff(z[6]) for z in prior];witnesses+=1
            for i,row in enumerate(a):
                value=sum(v*p for v,p in zip(row,point));assert q[i][0]<=value<=q[i][1];witness_rows+=1
    cases+=1;statuses[status]=statuses.get(status,0)+1
rows=[]
for z in csv.reader(open(sys.argv[1])):
    if z[0]=='case' and rows:verify(rows);rows=[]
    rows.append(z)
if rows:verify(rows)
assert cases==72 and cuts and contradictions and partial and lp_bounds
print(f'{cases} native bounded inverse cases; statuses {statuses}; {cuts} exact rational cut proofs; {contradictions} exact infeasibilities; {boxes} enclosures ({partial} budget-limited), {unresolved_infeasible} externally infeasible but not falsely certified; {truth} known feasible parameter checks; {lp_bounds} independent LP extrema checks max outside {max_lp_outside:.17g}; max interval contraction {max_reduction:.9g}; {witnesses} exact feasible midpoint witnesses/{witness_rows} rows')
