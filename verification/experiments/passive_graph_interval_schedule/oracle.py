from fractions import Fraction as F
import csv,sys,itertools
import numpy as np
from scipy.optimize import minimize,root
def ff(v):return F.from_float(float(v))
def exact_solve(a,b):
    n=len(b);a=[r[:]+[q] for r,q in zip(a,b)]
    for k in range(n):
        for i in range(k+1,n):
            h=a[i][k]/a[k][k]
            for j in range(k,n+1):a[i][j]-=h*a[k][j]
    x=[F(0)]*n
    for k in range(n-1,-1,-1):x[k]=(a[k][-1]-sum(a[k][j]*x[j] for j in range(k+1,n)))/a[k][k]
    return x
cases=accepted=withheld=steps=signs=cuts=exact_trajectories=exact_steps=exact_fields=branches=dense_trajectories=dense_steps=dense_fields=0
max_seed=max_width=max_reduction=max_outside=0.;statuses={}
rng=np.random.default_rng(704)
def verify(rows):
    global cases,accepted,withheld,steps,signs,cuts,exact_trajectories,exact_steps,exact_fields,branches,dense_trajectories,dense_steps,dense_fields,max_seed,max_width,max_reduction,max_outside
    kind,n,width,scale,status,completed,rc,vw,cutcount,limit=rows[0][1:];n=int(n);status=int(status);sf=ff(scale);cases+=1;statuses[status]=statuses.get(status,0)+1
    il=[ff(z[2]) for z in rows if z[0]=='initial'];ih=[ff(z[3]) for z in rows if z[0]=='initial']
    if status!=0:
        assert not any(z[0]=='step' for z in rows);withheld+=1;return
    accepted+=1;ol=il[:];oh=ih[:];sims=[];count=0
    for k in range(4):
        ns=[z for z in rows if z[0]=='node' and int(z[1])==k];es=[z for z in rows if z[0]=='edge' and int(z[1])==k];lr=next(z for z in rows if z[0]=='step' and int(z[1])==k)
        m=[[ff(z[3])/sf,ff(z[4])/sf] for z in ns];q=[[ff(z[5])/sf,ff(z[6])/sf] for z in ns];s=[[ff(z[7])/sf,ff(z[8])/sf] for z in ns];h=[[ff(z[9])/sf,ff(z[10])/sf] for z in ns];t=[[ff(z[11]),ff(z[12])] for z in ns]
        lo=[ff(z[13]) for z in ns];hi=[ff(z[14]) for z in ns]
        edges=[(int(z[2]),int(z[3]),[ff(z[4])/sf,ff(z[5])/sf]) for z in es]
        def row(i,x,lower):
            op=max if lower else min;old=ol[i] if lower else oh[i]
            f=op(v*(x[i]-old) for v in m[i])+op(v*x[i] for v in s[i])+op(v*max(x[i]-w,F(0)) for v in h[i] for w in t[i])-q[i][0 if lower else 1]
            for j,k,g in edges:
                if i not in (j,k):continue
                p=k if i==j else j;f+=op(v*(x[i]-x[p]) for v in g)
            return f<=0 if lower else f>=0
        a=[ff(lr[2])]*n;b=[ff(lr[3])]*n;seed=b[0]-a[0]
        for i in range(n):assert row(i,a,True) and row(i,b,False);signs+=2
        for z in rows:
            if z[0]!='cut' or int(z[1])!=k:continue
            i,l=int(z[2]),int(z[3]);v=ff(z[4])
            if l:assert a[i]<v<=b[i];a[i]=v;assert row(i,a,True)
            else:assert a[i]<=v<b[i];b[i]=v;assert row(i,b,False)
            cuts+=1;count+=1
        assert a==lo and b==hi
        for i in range(n):assert row(i,a,True) and row(i,b,False);signs+=2
        w=max(b-a for a,b in zip(lo,hi));assert w<=seed
        max_seed=max(max_seed,float(seed));max_width=max(max_width,float(w))
        if seed:max_reduction=max(max_reduction,float(1-w/seed))
        sims.append((m,q,s,h,t,edges,lo,hi));ol=lo;oh=hi;steps+=1
    assert count==int(cutcount)
    # Independent exact nonlinear branch enumeration for deterministic joint corner
    # trajectories on 2-node systems, not exhaustive over all time histories.
    if n==2:
        for trial in range(10):
            rng2=np.random.default_rng(trial+123);x=[(il[i],ih[i])[0 if trial==0 else 1 if trial==1 else int(rng2.integers(2))] for i in range(n)]
            exact_trajectories+=1
            for m,q,s,h,t,e,lo,hi in sims:
                def sel(p):return p[0 if trial==0 else 1 if trial==1 else int(rng2.integers(2))]
                mass=[sel(v) for v in m];load=[sel(v) for v in q];hh=[sel(v) for v in h];tt=[sel(v) for v in t]
                a=[[F(0)]*n for _ in range(n)]
                for i in range(n):a[i][i]=sel(s[i])+mass[i]
                for i,j,g in e:
                    v=sel(g);a[i][i]+=v;a[j][j]+=v;a[i][j]-=v;a[j][i]-=v
                valid=[]
                for mask in itertools.product((0,1),repeat=n):
                    aa=[r[:] for r in a];bb=[load[i]+mass[i]*x[i] for i in range(n)]
                    for i,v in enumerate(mask):
                        if v:aa[i][i]+=hh[i];bb[i]+=hh[i]*tt[i]
                    y=exact_solve(aa,bb);branches+=1
                    if all(y[i]>=tt[i] if v else y[i]<=tt[i] for i,v in enumerate(mask)):valid.append(y)
                assert valid and all(v==valid[0] for v in valid)
                x=valid[0];assert all(lo[i]<=x[i]<=hi[i] for i in range(n));exact_steps+=1;exact_fields+=n
    # Continuous sampled parameter trajectories with independent dense convex solve.
    for _ in range(12):
        def blend(p):return float(p[0])+rng.random()*float(p[1]-p[0])
        x=np.array([blend([a,b]) for a,b in zip(il,ih)]);dense_trajectories+=1
        for m,q,s,h,t,e,lo,hi in sims:
            mm=np.array([blend(v) for v in m]);qq=np.array([blend(v) for v in q]);hh=np.array([blend(v) for v in h]);tt=np.array([blend(v) for v in t]);a=np.diag([blend(v) for v in s])
            for i,j,g in e:
                v=blend(g);a[i,i]+=v;a[j,j]+=v;a[i,j]-=v;a[j,i]-=v
            def fun(v):return .5*v@a@v+.5*hh@np.maximum(v-tt,0)**2-qq@v+.5*mm@(v-x)**2
            def grad(v):return a@v+hh*np.maximum(v-tt,0)-qq+mm*(v-x)
            p=minimize(fun,x,jac=grad,method='BFGS',options={'gtol':1e-10});v=root(grad,p.x,tol=1e-11).x
            assert np.max(abs(grad(v)))<1e-8
            err=max(0.,max(float(lo[i])-v[i] for i in range(n)),max(v[i]-float(hi[i]) for i in range(n)))
            max_outside=max(max_outside,err);assert err<1e-8;x=v;dense_steps+=1;dense_fields+=n
rows=[]
for z in csv.reader(open(sys.argv[1])):
    if z[0]=='case' and rows:verify(rows);rows=[]
    rows.append(z)
if rows:verify(rows)
assert cases==108 and accepted and cuts
print(f'{cases} native interval schedules, statuses {statuses}; {steps} certified steps; {signs} exact seed/final row signs, {cuts} exact replayed state cuts; {exact_trajectories} exact endpoint trajectories/{exact_steps} roots/{exact_fields} fields via {branches} branch systems; {dense_trajectories} continuous trajectories/{dense_steps} roots/{dense_fields} fields, numerical outside {max_outside:.17g}; max seed width {max_seed:.17g}, max final width {max_width:.17g}, maximum step width reduction {max_reduction:.9g}')
