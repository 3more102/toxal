"""Exact rational residual breakpoint audit and independent high-accuracy ODE replay."""
import csv,sys
from pathlib import Path
from collections import defaultdict
from fractions import Fraction
import numpy as np
from scipy.integrate import solve_ivp
def F(v):return Fraction.from_float(float(v))
def rows(p):
    with p.open(newline="") as h:return list(csv.DictReader(h))
def main(out):
    nodes=defaultdict(list);edges=defaultdict(list);traj=defaultdict(list);audits=defaultdict(list)
    for r in rows(out/"nodes.csv"):nodes[int(r["case"]),int(r["step"])].append(r)
    for r in rows(out/"edges.csv"):edges[int(r["case"]),int(r["step"])].append(r)
    for r in rows(out/"trajectory.csv"):traj[int(r["case"]),int(r["endpoint"])].append(F(r["value"]))
    for r in rows(out/"audit.csv"):audits[int(r["case"])].append(r)
    total=intervals=sampled=0;maxnumerical=0.;maxratio=0.;maxdefect=0.;maxreference_delta=0.;tight=0;ind=[]
    for r in rows(out/"summary.csv"):
        i=int(r["case"]);n=int(r["n"]);count=int(r["steps"]);assert int(r["status"])==0
        u=np.array([float(v) for v in traj[i,0]]);u2=u.copy();acc=Fraction(0);rect=Fraction(0);case_error=0.;caseref=0.;case_defect=0.;work=0;cross=0
        for k,rr in enumerate(audits[i]):
            table=nodes[i,k];c=[F(q["capacity"])for q in table];q=[F(q["source"])for q in table]
            s=[F(v["baseline"])for v in table];h=[F(v["activated"])for v in table];tau=[F(v["threshold"])for v in table];dt=F(table[0]["duration"])
            links=[(int(x["a"]),int(x["b"]),F(x["conductance"]))for x in edges[i,k]]
            a,b=traj[i,k],traj[i,k+1];du=[v-u for u,v in zip(a,b)]
            split={Fraction(0),Fraction(1)}
            for j in range(n):
                if h[j] and du[j]:
                    t=(tau[j]-a[j])/du[j]
                    if 0<t<1:split.add(t)
            split=sorted(split);assert len(split)-1==int(rr["intervals"])
            intervals+=len(split)-1;cross+=len(split)-2;work+=(2*n+len(links))*len(split)
            def exact_rate(t):
                x=[aa+t*dd for aa,dd in zip(a,du)]
                z=[c[j]*du[j]/dt+s[j]*x[j]+h[j]*max(0,x[j]-tau[j])-q[j] for j in range(n)]
                for j,l,g in links:
                    flux=g*(x[j]-x[l]);z[j]+=flux;z[l]-=flux
                return max(abs(z[j]/c[j]) for j in range(n))
            vals=[exact_rate(t)for t in split];top=max(vals);bound=dt*sum((v-u)*(p+q)/2 for u,v,p,q in zip(split,split[1:],vals,vals[1:]))
            acc+=bound;rect+=dt*top
            for label,value in [("supremum",top),("rectangle",dt*top),("trapezoid",bound),("accumulated",acc)]:
                got=Fraction(rr[label]);err=float(abs(got-value)/max(Fraction(1),abs(value)))
                assert err<5e-14,(i,k,label,err);case_defect=max(case_defect,err)
            cn=np.array(c,float);qn=np.array(q,float);sn=np.array(s,float);hn=np.array(h,float);tn=np.array(tau,float)
            def fun(t,x):
                y=qn-sn*x-hn*np.maximum(x-tn,0)
                for j,l,g in links:
                    flux=float(g)*(x[j]-x[l]);y[j]-=flux;y[l]+=flux
                return y/cn
            # Two independent tolerance settings/methods; compare actual ODE
            # states at 65 times within each declared load interval.
            times=np.linspace(0,float(dt),65)
            o=solve_ivp(fun,(0,float(dt)),u,method="DOP853",rtol=1e-11,atol=1e-12,t_eval=times)
            p=solve_ivp(fun,(0,float(dt)),u2,method="RK45",rtol=2e-12,atol=2e-13,t_eval=times)
            assert o.success and p.success
            u=o.y[:,-1];u2=p.y[:,-1]
            affine=np.array(a,float)[:,None]+np.array(du,float)[:,None]*(times/float(dt))
            err=float(np.max(np.abs(o.y-affine)));ref=float(np.max(np.abs(o.y-p.y)))
            assert err<=float(acc)+10*ref+1e-9,(i,k,err,float(acc),ref)
            assert ref<1e-7,(i,k,ref)
            case_error=max(case_error,err);caseref=max(caseref,ref)
            sampled+=o.y.size;total+=1
        assert work==int(r["row_work"])
        assert abs(float(r["estimate"])-float(acc))<1e-12
        if acc<rect:tight+=1
        ratio=case_error/float(acc) if acc else 0.
        maxratio=max(maxratio,ratio);maxnumerical=max(maxnumerical,case_error);maxdefect=max(maxdefect,case_defect);maxreference_delta=max(maxreference_delta,caseref)
        ind.append((i,n,count,cross,float(acc),float(rect),case_error,ratio,case_defect,caseref))
    with (out/"independent.csv").open("w",newline="")as f:
        w=csv.writer(f,lineterminator="\n");w.writerow("case nodes steps hinge_crossings trapezoid_bound rectangle_bound max_sample_error observed_ratio exact_rational_diagnostic_defect independent_ode_discrepancy".split());w.writerows(ind)
    print("cases",len(ind),"implicit steps",total,"reconstruction subintervals",intervals,"sampled ODE values",sampled,
          "exact residual diagnostic max discrepancy",maxdefect,"max independent ODE discrepancy",maxreference_delta,
          "sample error/estimate max ratio",maxratio,"max sample error",maxnumerical,"trapezoid tighter",tight)
if __name__=="__main__":main(Path(sys.argv[1]))
