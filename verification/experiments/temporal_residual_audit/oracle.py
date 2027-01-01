"""Independent small semidiscrete heat reference; does not import Toxal."""
import csv,sys
from pathlib import Path
import numpy as np
from scipy.linalg import expm,solve
root=Path(sys.argv[1])
def table(name):return list(csv.DictReader((root/name).open()))
fields={}; aud={}
for r in table("field.csv"):fields.setdefault(int(r["case"]),[]).append(float(r["value"]))
for r in table("audit.csv"):aud.setdefault(int(r["case"]),[]).append(r)
rows=[];maxfield=maxaudit=0;sub_count=0;maxratio=0
for r in table("summary.csv"):
    case,n,v,steps,method=map(int,[r[k] for k in ("case","n","variant","steps","method")]);th=.5 if method else 1.;dt=1/steps
    m=(2+np.arange(n))/n;K=np.zeros((n,n));source=(1+2*np.arange(n))/n
    for i in range(n-1):
        K[i,i]+=n;K[i+1,i+1]+=n;K[i,i+1]-=n;K[i+1,i]-=n
    bconst=np.zeros(n)
    if v==4:
        g=1/(1/(2*n)+1/2);K[-1,-1]+=g;bconst[-1]=290*g
    ss=([0,.31,.73],[2,0,1]) if v in (1,3,4) else (([0,.31,.73],[0,2,0]) if v==2 else ([0],[1]))
    fs=([0,.19,.68],[1,3,0]) if v==3 else ([0],[0])
    def value(t,s):return s[1][np.searchsorted(s[0],t,side="right")-1]
    def load(t):
        B=bconst+source*value(t,ss);B[0]+=3*value(t,fs);return B
    u=300+.4*np.arange(n);exact=u.copy();Bsum=0.;norm=lambda a:float(np.linalg.norm(a/np.sqrt(m)))
    for step in range(steps):
        a=step*dt;b=(step+1)*dt;cuts=sorted({a,b,*(x for x in ss[0]+fs[0] if a<x<b)})
        fmean=sum((right-left)*load(left) for left,right in zip(cuts,cuts[1:]))/(b-a)
        new=u+solve(np.diag(m)/dt+th*K,fmean-K@u,assume_a="pos")
        local=0.
        for left,right in zip(cuts,cuts[1:]):
            F=load(left)
            # Augment homogeneous ODE with constant affine forcing.
            generator=np.zeros((n+1,n+1));generator[:n,:n]=-K/m[:,None];generator[:n,-1]=F/m
            exact=(expm((right-left)*generator)@np.r_[exact,1])[:n]
            vel=(new-u)/(b-a)
            def res(t):
                w=(t-a)/(b-a);return m*vel+K@((1-w)*u+w*new)-F
            local+=(right-left)/2*(norm(res(left))+norm(res(right)))
        Bsum+=local
        native=aud[case][step]; actual=float(native["interval_bound"]);cumulative=float(native["cumulative_bound"])
        assert int(native["subintervals"])==len(cuts)-1,(case,step)
        sub_count+=len(cuts)-1
        maxaudit=max(maxaudit,abs(actual-local),abs(cumulative-Bsum))
        assert abs(actual-local)<2e-9 and abs(cumulative-Bsum)<2e-9,(case,step,actual,local)
        # Contractivity evaluated in exact semidiscrete model (floating expm reference).
        err=float(np.linalg.norm((new-exact)*np.sqrt(m)))
        assert err<=cumulative+2e-9,(case,step,err,cumulative)
        maxratio=max(maxratio,err/max(cumulative,1e-15))
        u=new
    deviation=float(np.max(abs(u-fields[case])));maxfield=max(maxfield,deviation)
    assert deviation<3e-10,(case,deviation)
    final_error=float(np.linalg.norm((np.array(fields[case])-exact)*np.sqrt(m)))
    native_bound=float(r["bound"]);assert final_error<=native_bound+2e-9
    rows.append([case,n,v,steps,method,final_error,native_bound,deviation,float(r["max_cell_energy_defect"])])
with (root/"independent.csv").open("w") as f:
    w=csv.writer(f);w.writerow(["case","n","variant","steps","method","mass_norm_error","native_bound","native_dense_reference_max_K","energy_defect_J"]);w.writerows(rows)
print(len(rows),"independent cases;",sub_count,"true-load segments; max field mismatch",maxfield,"max residual trapezoid discrepancy",maxaudit,"max observed error/bound",maxratio)
