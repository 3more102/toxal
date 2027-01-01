"""Independent dense finite-volume line and exact time evolution."""
import csv,sys
from pathlib import Path
import numpy as np
from scipy.linalg import solve,expm
root=Path(sys.argv[1])
def read(name):return list(csv.DictReader((root/name).open()))
traces={};fields={}
for r in read("trace.csv"):traces.setdefault(int(r["case"]),[]).append(r)
for r in read("field.csv"):fields.setdefault(int(r["case"]),[]).append((float(r["event_value"]),float(r["average_value"])))
rows=[];mx=ml=0.;total=0;pulses={}
for row in read("summary.csv"):
    id,n,v,ks,method=map(int,[row[k] for k in ("case","n","variant","nominal_steps","method")]);dt=1/ks;theta=.5 if method else 1.
    m=(2+np.arange(n))/n;q=(1+3*np.arange(n))/n;K=np.zeros((n,n));b=np.zeros(n)
    for i in range(n-1):K[i:i+2,i:i+2]+=n*np.array([[1,-1],[-1,1]])
    if v==5:K+=np.eye(n)/n;b+=290/n
    ss=([0,.5],[2,0]) if v==1 else (([0,.5],[0,2]) if v==2 else (([0,.31,.73],[2,0,1]) if v>=3 else ([0],[1])))
    ws=([0,.19,.68],[1,3,0]) if v>=3 else ([0],[1])
    fs=([0,.23,.91],[0,2,1]) if v>=4 else ([0],[0])
    def value(t,s):return s[1][np.searchsorted(s[0],t,side="right")-1]
    def load(t):
        F=b+q*value(t,ss)
        if v>=3:F[0]+=3*value(t,ws)
        if v>=4:F[-1]-=value(t,fs)
        return F
    T0=300+.4*np.arange(n);u=T0.copy();av=T0.copy();exact=T0.copy()
    def advance(u,dt,F):return u+solve(np.diag(m)/dt+theta*K,F-K@u,assume_a="pos")
    # Independent input steps, exact event partitions and piecewise exponentials.
    times=sorted({0,1,*ss[0],*ws[0],*fs[0]})
    for a,z in zip(times,times[1:]):
        A=np.zeros((n+1,n+1));A[:n,:n]=-K/m[:,None];A[:n,-1]=load(a)/m
        exact=(expm((z-a)*A)@np.r_[exact,1])[:n]
    for j in range(ks):
        a=j*dt;z=(j+1)*dt;cuts=sorted({a,z,*(x for x in times if a<x<z)})
        avg=sum((s-r)*load(r) for r,s in zip(cuts,cuts[1:]))/(z-a)
        av=advance(av,dt,avg)
    end=0.
    for r in traces[id]:
        total+=1;a,z,h=map(float,[r["start"],r["end"],r["dt"]]);assert a==end and h==z-a and 0<h<=dt and not any(a<x<z for x in times)
        assert float(r["source_scale"])==value(a,ss) and float(r["shared_flux_scale"])==value(a,ws)
        assert float(r["right_override"])==(value(a,fs) if v>=4 else -1)
        un=advance(u,h,load(a));sourceJ=h*sum(q)*value(a,ss)
        # q + wall load - K u_theta = capacity derivative. Outward positive.
        weighted=(1-theta)*u+theta*un
        outwardJ=h*(sum(K@weighted)-sum(b))
        if v>=3:outwardJ-=h*3*value(a,ws)
        if v>=4:outwardJ+=h*value(a,fs)
        storedJ=float(m@(un-u))
        dl=max(abs(float(r["source_J"])-sourceJ),abs(float(r["outward_J"])-outwardJ),abs(float(r["stored_J"])-storedJ))
        ml=max(ml,dl);assert dl<1e-10,(id,r,dl)
        u=un;end=z
    assert end==1
    a=np.asarray(fields[id]);deviation=float(max(np.max(abs(a[:,0]-u)),np.max(abs(a[:,1]-av))))
    mx=max(mx,deviation);assert deviation<4e-10,(id,deviation)
    event_error=float(np.linalg.norm((a[:,0]-exact)*np.sqrt(m)));average_error=float(np.linalg.norm((a[:,1]-exact)*np.sqrt(m)))
    rows.append([id,n,v,ks,method,len(traces[id]),event_error,average_error,deviation])
    if ks==1 and v in (1,2):pulses[(n,method,v)]=(a.copy(),exact.copy())
for n in (1,2,6):
    for method in (0,1):
        early,xe=pulses[n,method,1];late,xl=pulses[n,method,2]
        assert np.array_equal(early[:,1],late[:,1]),(n,method)
        if n>1:assert np.linalg.norm(early[:,0]-late[:,0])>0.01 and np.linalg.norm(xe-xl)>0.01
with (root/"independent.csv").open("w") as f:
    w=csv.writer(f);w.writerow(["case","n","variant","nominal_steps","method","event_steps","event_error","average_error","dense_error_K"]);w.writerows(rows)
print(len(rows),"independent cases;",total,"event steps; max dense field deviation",mx,"energy ledger difference",ml)
print("nonconstant forcing, event-error lower/greater/equal within 1e-10:",
      *[sum(r[2]!=0 and sign*(r[7]-r[6])>1e-10 for r in rows) for sign in (1,-1)],
      sum(r[2]!=0 and abs(r[7]-r[6])<=1e-10 for r in rows))
for method in (0,1):
    early,xe=pulses[6,method,1];late,xl=pulses[6,method,2]
    print("six-cell equal-integral pulses method",method,"native average endpoints difference",np.linalg.norm(early[:,1]-late[:,1]),"event difference",np.linalg.norm(early[:,0]-late[:,0]),"exact difference",np.linalg.norm(xe-xl))
