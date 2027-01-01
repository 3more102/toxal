"""Brute-force exact rational upper envelope from all pairwise intersections."""
import csv,itertools,sys
from collections import defaultdict
from fractions import Fraction as Q
from pathlib import Path
def F(x):return Q.from_float(float(x))
def rows(p):
    with p.open(newline="") as h:return list(csv.DictReader(h))
def exact_integral(endpoints):
    # Every signed line crossing in (0,1), not a convex hull implementation.
    lines=[(sgn*a,sgn*(b-a))for a,b in endpoints for sgn in (1,-1)]
    knots={Q(0),Q(1)}
    for (a,u),(b,v) in itertools.combinations(lines,2):
        if u!=v:
            x=(b-a)/(u-v)
            if 0<x<1:knots.add(x)
    knots=sorted(knots)
    vals=[max(a+u*x for a,u in lines)for x in knots]
    integral=sum((b-a)*(u+v)/2 for a,b,u,v in zip(knots,knots[1:],vals,vals[1:]))
    return integral,(vals[0]+vals[-1])/2,len(knots)-1
def err(a,b):return float(abs(Q(a)-b)/max(Q(1),abs(b)))
def main(out):
    lines=defaultdict(list);nodes=defaultdict(list);edges=defaultdict(list);ep=defaultdict(list);hulls=defaultdict(list)
    for r in rows(out/"lines.csv"):lines[int(r["case"])].append((Q(r["left"]),Q(r["right"])))
    for r in rows(out/"nodes.csv"):nodes[int(r["case"]),int(r["step"])].append(r)
    for r in rows(out/"edges.csv"):edges[int(r["case"]),int(r["step"])].append(r)
    for r in rows(out/"trajectory.csv"):ep[int(r["case"]),int(r["endpoint"])].append(F(r["value"]))
    for r in rows(out/"hull_steps.csv"):hulls[int(r["case"])].append(r)
    generic=[];worst=worstgraph=0.;pairs=0;segments=0;reduced=0
    for r in rows(out/"envelope.csv"):
        i=int(r["case"]);e,t,k=exact_integral(lines[i]);pairs+=len(lines[i])*(2*len(lines[i])-1);segments+=int(r["active"])
        d=max(err(r["integral"],e),err(r["trapezoid"],t));assert d<5e-14,(i,d)
        if e<t:reduced+=1
        worst=max(worst,d);generic.append((i,len(lines[i]),k,int(r["active"]),d,float(1-e/t) if t else 0.))
    old={int(r["case"]):r for r in rows(out/"independent.csv")}
    graph=[];tight=0;steps=intervals=0;max_shrink=max_ratio=0.
    for meta in rows(out/"summary.csv"):
        i=int(meta["case"]);n=int(meta["n"]);total=trapezoid=Q(0);case_error=0.;case_active=0
        for k,r in enumerate(hulls[i]):
            a,b=ep[i,k],ep[i,k+1];du=[y-x for x,y in zip(a,b)]
            table=nodes[i,k];c=[F(v["capacity"])for v in table];q=[F(v["source"])for v in table]
            s=[F(v["baseline"])for v in table];h=[F(v["activated"])for v in table];tau=[F(v["threshold"])for v in table];dt=F(table[0]["duration"])
            links=[(int(x["a"]),int(x["b"]),F(x["conductance"]))for x in edges[i,k]]
            split={Q(0),Q(1)}
            for j in range(n):
                if h[j] and du[j]:
                    x=(tau[j]-a[j])/du[j]
                    if 0<x<1:split.add(x)
            split=sorted(split);assert len(split)-1==int(r["intervals"])
            def rate(t):
                x=[u+t*v for u,v in zip(a,du)]
                v=[c[j]*du[j]/dt+s[j]*x[j]+h[j]*max(0,x[j]-tau[j])-q[j]for j in range(n)]
                for j,l,g in links:
                    flux=g*(x[j]-x[l]);v[j]+=flux;v[l]-=flux
                return [v[j]/c[j]for j in range(n)]
            integral=trap=Q(0)
            for u,v in zip(split,split[1:]):
                e,t,p=exact_integral(list(zip(rate(u),rate(v))))
                integral+=dt*(v-u)*e;trap+=dt*(v-u)*t
                intervals+=1
            total+=integral;trapezoid+=trap;steps+=1;case_active+=int(r["active"])
            e=max(err(r["envelope"],integral),err(r["trapezoid"],trap),err(r["accumulated"],total))
            assert e<5e-14,(i,k,e)
            case_error=max(case_error,e)
        worstgraph=max(worstgraph,case_error)
        if total<trapezoid:tight+=1
        shrink=float(1-total/trapezoid) if trapezoid else 0.;max_shrink=max(max_shrink,shrink)
        sample=float(old[i]["max_sample_error"]);ref=float(old[i]["independent_ode_discrepancy"])
        assert sample<=float(total)+10*ref+1e-9,(i,sample,float(total))
        ratio=sample/float(total) if total else 0.;max_ratio=max(max_ratio,ratio)
        graph.append((i,n,int(meta["steps"]),case_active,float(total),float(trapezoid),shrink,case_error,sample,ratio))
    for name,header,data in [
       ("generic_independent.csv","case lines brute_force_intervals native_active_segments max_diagnostic_error relative_trapezoid_reduction",generic),
       ("graph_independent.csv","case nodes steps active_segments envelope trapezoid reduction max_diagnostic_error sampled_error sampled_error_ratio",graph)]:
        with (out/name).open("w",newline="")as f:
            w=csv.writer(f,lineterminator="\n");w.writerow(header.split());w.writerows(data)
    from decimal import Decimal,localcontext
    cn=defaultdict(list)
    for v in rows(out/"cn.csv"):cn[int(v["case"])].append(v)
    cnresults=[];cnmax=0.;cn_error=0.
    for i,rr in sorted(cn.items()):
        accum=trap=Q(0);maxerr=0.
        for r in rr:
            lam=F(r["lambda"]);dt=Q(2,int(r["steps"]));a,b=F(r["left"]),F(r["right"])
            sl=(b-a)/dt
            e,t,_=exact_integral([(sl+lam*a,sl+lam*b)])
            e*=dt;t*=dt;accum+=e;trap+=t
            d=max(err(r["estimate"],e),err(r["trapezoid"],t),err(r["accumulated"],accum));assert d<5e-14
            cn_error=max(cn_error,d)
            with localcontext() as ctx:
                ctx.prec=60
                for j in range(33):
                    t0=dt*(int(r["step"])+Q(j,32));xx=(-Decimal(lam.numerator)/Decimal(lam.denominator)*Decimal(t0.numerator)/Decimal(t0.denominator)).exp()
                    affine=a+Q(j,32)*(b-a)
                    ee=abs(Q(xx)-affine)
                    assert ee <= accum+Q(1,10**12)
                    maxerr=max(maxerr,float(ee))
        reduction=float(1-accum/trap) if trap else 0.
        cnmax=max(cnmax,reduction)
        cnresults.append((i,float(accum),float(trap),reduction,maxerr))
    with (out/"cn_independent.csv").open("w",newline="")as f:
        w=csv.writer(f,lineterminator="\n");w.writerow("case exact_envelope exact_trapezoid reduction max_sample_analytic_ode_error".split());w.writerows(cnresults)
    print("manufactured scalar CN cases",len(cnresults),"maximum envelope reduction",cnmax,"max rational diagnostic discrepancy",cn_error)
    print("generic exact cases",len(generic),"signed pair checks",pairs,"native active segments",segments,"max diagnostic discrepancy",worst,"generic strictly tighter",reduced,
          "actual graph schedules",len(graph),"implicit steps",steps,"hinge intervals",intervals,"max graph discrepancy",worstgraph,
          "graph strictly tighter",tight,"max estimate reduction",max_shrink,"max sampled error/envelope",max_ratio)
if __name__=="__main__":main(Path(sys.argv[1]))
