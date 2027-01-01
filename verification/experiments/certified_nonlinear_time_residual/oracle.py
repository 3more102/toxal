"""Exact rational nonlinear residual integration, check every binary64 upper bound.

Uses complete pairwise line crossing enumeration, not the native certified
subdivision/envelope algorithm. Independent ODE replay is provided by the
existing nonlinear_graph_time_residual oracle on these same trajectories.
"""
import csv,itertools,sys
from pathlib import Path
from collections import defaultdict,Counter
from fractions import Fraction as Q
def F(x):return Q.from_float(float(x))
def rows(p):
    with p.open(newline="") as h:return list(csv.DictReader(h))
def envelope(endpoints):
    signed=[(s*a,s*(b-a))for a,b in endpoints for s in (1,-1)]
    split={Q(0),Q(1)}
    for (a,b),(c,d) in itertools.combinations(signed,2):
        if b!=d:
            t=(c-a)/(b-d)
            if 0<t<1:split.add(t)
    split=sorted(split)
    y=[max(a+b*t for a,b in signed)for t in split]
    return sum((b-a)*(u+v)/2 for a,b,u,v in zip(split,split[1:],y,y[1:])),len(split)-1
def main(out):
    nodes=defaultdict(list);edges=defaultdict(list);ep=defaultdict(list);bound=defaultdict(list)
    for r in rows(out/"nodes.csv"):nodes[int(r["case"]),int(r["step"])].append(r)
    for r in rows(out/"edges.csv"):edges[int(r["case"]),int(r["step"])].append(r)
    for r in rows(out/"trajectory.csv"):ep[int(r["case"]),int(r["endpoint"])].append(F(r["value"]))
    for r in rows(out/"certified_steps.csv"):bound[int(r["case"]),int(r["budget"])].append(r)
    old={int(r["case"]):r for r in rows(out/"independent.csv")}
    meta={int(r["case"]):r for r in rows(out/"summary.csv")}
    refs={};splits=active=0
    for i,r in sorted(meta.items()):
        n=int(r["n"]);steps=int(r["steps"]);result=[]
        for k in range(steps):
            t=nodes[i,k];c=[F(x["capacity"])for x in t];source=[F(x["source"])for x in t]
            s=[F(x["baseline"])for x in t];h=[F(x["activated"])for x in t];tau=[F(x["threshold"])for x in t];dt=F(t[0]["duration"])
            links=[(int(x["a"]),int(x["b"]),F(x["conductance"]))for x in edges[i,k]]
            a,b=ep[i,k],ep[i,k+1];du=[y-x for x,y in zip(a,b)]
            split={Q(0),Q(1)}
            for j in range(n):
                if h[j] and du[j]:
                    p=(tau[j]-a[j])/du[j]
                    if 0<p<1:split.add(p)
            split=sorted(split);splits+=len(split)-1
            def rate(p):
                u=[v+p*w for v,w in zip(a,du)]
                r=[s[j]*u[j]+h[j]*max(0,u[j]-tau[j])-source[j]for j in range(n)]
                for j,l,g in links:
                    v=g*(u[j]-u[l]);r[j]+=v;r[l]-=v
                return [du[j]/dt+r[j]/c[j] for j in range(n)]
            exact=Q(0)
            for p,q in zip(split,split[1:]):
                value,segments=envelope(list(zip(rate(p),rate(q))))
                exact+=dt*(q-p)*value;active+=segments
            result.append(exact)
        refs[i]=result
    rows_out=[];counts=Counter();stats=defaultdict(list);ambiguity=0;stepchecks=0;max_ratio=0.;maxsample=0.;improved=0
    bycase=defaultdict(list)
    for r in rows(out/"certificates.csv"):
        i,cap=int(r["case"]),int(r["budget"]);status=int(r["status"]);counts[status]+=1
        assert status in (0,1),(i,cap,status)
        exactsum=Q(0);upper=Q(0);marginal=0
        assert len(bound[i,cap])==len(refs[i])
        for k,(q,step) in enumerate(zip(refs[i],bound[i,cap])):
            exactsum+=q;v=F(step["integral_upper"]);upper=F(step["accumulated_upper"])
            assert v>=q and upper>=exactsum,(i,cap,k,v,q,upper,exactsum)
            assert int(step["affine_leaves"])+int(step["ambiguous_leaves"])<=cap
            marginal+=int(step["ambiguous_leaves"]);stepchecks+=1
        assert upper==F(r["final_upper"]),(i,cap)
        if status==0:
            assert marginal==0 and all(int(x["inner_limited_leaves"])==0 for x in bound[i,cap])
        ambiguity+=marginal
        ratio=float(upper/exactsum) if exactsum else 1.;max_ratio=max(max_ratio,ratio)
        oldsample=float(old[i]["max_sample_error"]);reference_error=float(old[i]["independent_ode_discrepancy"])
        assert oldsample<=float(upper)+10*reference_error+1e-9
        sample_ratio=oldsample/float(upper) if upper else 0.;maxsample=max(maxsample,sample_ratio)
        stats[cap].append(ratio);bycase[i].append((cap,upper))
        rows_out.append((i,cap,status,float(exactsum),float(upper),ratio,sample_ratio,marginal))
    for i,g in bycase.items():
        if sorted(g)[-1][1]<sorted(g)[0][1]:improved+=1
    with (out/"certified_independent.csv").open("w",newline="")as f:
        w=csv.writer(f,lineterminator="\n");w.writerow("case budget status exact_integral certified_upper ratio sampled_error_ratio unresolved_hinge_leaves".split());w.writerows(rows_out)
    print("independent exact graph schedules",len(refs),"hinge intervals",splits,"pairwise-envelope intervals",active,
          "budgeted certificates",len(rows_out),"statuses",dict(counts),"exact step containment checks",stepchecks,
          "unresolved hinge leaves",ambiguity,"improved cases",improved,"max upper/exact",max_ratio,
          "max independent sampled error/upper",maxsample)
    for cap,ratios in sorted(stats.items()):print("outer budget",cap,"max upper/exact",max(ratios),"mean upper/exact",sum(ratios)/len(ratios))
if __name__=="__main__":main(Path(sys.argv[1]))
