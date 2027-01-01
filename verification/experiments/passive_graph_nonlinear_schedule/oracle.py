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
cases=accepted=withheld=steps=signs=exact_steps=exact_fields=branches=dense_fields=passive_steps=0
max_error=max_outside=max_balance=max_width=0.;statuses={}
def verify(rows):
    global cases,accepted,withheld,steps,signs,exact_steps,exact_fields,branches,dense_fields,passive_steps,max_error,max_outside,max_balance,max_width
    kind,n,mode,scale,status,completed,fw,iw,ow=rows[0][1:];n=int(n);mode=int(mode);status=int(status);sf=ff(scale);cases+=1;statuses[status]=statuses.get(status,0)+1
    initial=[ff(z[2]) for z in rows if z[0]=='initial']
    if status!=0:
        assert not any(z[0]=='step' for z in rows);withheld+=1;return
    accepted+=1;ol=initial[:];oh=initial[:];previous=initial[:];exact=initial[:];ref=np.array(initial,dtype=float)
    for k in range(6):
        ns=[z for z in rows if z[0]=='node' and int(z[1])==k];es=[z for z in rows if z[0]=='edge' and int(z[1])==k];lr=next(z for z in rows if z[0]=='step' and int(z[1])==k)
        m=[ff(z[3])/sf for z in ns];q=[ff(z[4])/sf for z in ns];s=[ff(z[5])/sf for z in ns];h=[ff(z[6])/sf for z in ns];t=[ff(z[7]) for z in ns]
        lo=[ff(z[8]) for z in ns];hi=[ff(z[9]) for z in ns];x=[ff(z[10]) for z in ns]
        a=[[F(0)]*n for _ in range(n)]
        for i in range(n):a[i][i]=s[i]
        edges=[]
        for z in es:
            i,j=int(z[2]),int(z[3]);g=ff(z[4])/sf;edges.append((i,j,g));a[i][i]+=g;a[j][j]+=g;a[i][j]-=g;a[j][i]-=g
        for i in range(n):
            fl=m[i]*(lo[i]-ol[i])+sum(v*y for v,y in zip(a[i],lo))+h[i]*max(lo[i]-t[i],F(0))-q[i]
            fh=m[i]*(hi[i]-oh[i])+sum(v*y for v,y in zip(a[i],hi))+h[i]*max(hi[i]-t[i],F(0))-q[i]
            assert fl<=0 and fh>=0 and lo[i]<=x[i]<=hi[i];signs+=2
        # Exact original equation with true rational prior state, exhaustive branches.
        if n<=3:
            valid=[]
            for mask in itertools.product((0,1),repeat=n):
                aa=[r[:] for r in a];bb=[q[i]+m[i]*exact[i] for i in range(n)]
                for i,act in enumerate(mask):
                    aa[i][i]+=m[i]
                    if act:aa[i][i]+=h[i];bb[i]+=h[i]*t[i]
                y=exact_solve(aa,bb);branches+=1
                if all(y[i]>=t[i] if act else y[i]<=t[i] for i,act in enumerate(mask)):valid.append(y)
            assert valid and all(v==valid[0] for v in valid)
            assert all(lo[i]<=valid[0][i]<=hi[i] for i in range(n))
            if mode==0:assert sum(m[i]*valid[0][i]**2 for i in range(n))<=sum(m[i]*exact[i]**2 for i in range(n))
            exact=valid[0];exact_steps+=1;exact_fields+=n
        aa=np.array(a,dtype=float);mm=np.array(m,dtype=float);hh=np.array(h,dtype=float);tt=np.array(t,dtype=float);qq=np.array(q,dtype=float)
        def fun(v):return .5*v@aa@v+.5*hh@np.maximum(v-tt,0)**2-qq@v+.5*mm@(v-ref)**2
        def grad(v):return aa@v+hh*np.maximum(v-tt,0)-qq+mm*(v-ref)
        p=minimize(fun,ref,jac=grad,method='BFGS',options={'gtol':1e-10})
        nxt=root(grad,p.x,tol=1e-11).x;assert np.max(abs(grad(nxt)))<1e-8
        err=max(abs(nxt-np.array(x,dtype=float)));max_error=max(max_error,err);assert err<1e-8
        outside=max(0.,max(float(lo[i])-nxt[i] for i in range(n)),max(nxt[i]-float(hi[i]) for i in range(n)))
        max_outside=max(max_outside,outside);assert outside<1e-8
        if mode==0:assert mm@(nxt*nxt)<=mm@(ref*ref)+1e-10;passive_steps+=1
        # Independently evaluate observed quadratic ledger from exported
        # representative and previous midpoint, compare with native values.
        before=sum(m[i]*previous[i]**2/2 for i in range(n));after=sum(m[i]*x[i]**2/2 for i in range(n))
        inc=sum(m[i]*(x[i]-previous[i])**2/2 for i in range(n));diss=sum(s[i]*x[i]**2+h[i]*x[i]*max(x[i]-t[i],F(0)) for i in range(n))+sum(g*(x[i]-x[j])**2 for i,j,g in edges)
        work=sum(q[i]*x[i] for i in range(n));balance=after-before+inc+diss-work
        for expected,actual in zip([before,after,inc,diss,work,balance],lr[2:8]):
            assert abs(float(expected)-float(ff(actual)/sf))<1e-9
        max_balance=max(max_balance,abs(float(balance)));max_width=max(max_width,max(float(b-a) for a,b in zip(lo,hi)))
        ref=nxt;ol=lo;oh=hi;previous=x;steps+=1;dense_fields+=n
rows=[]
for z in csv.reader(open(sys.argv[1])):
    if z[0]=='case' and rows:verify(rows);rows=[]
    rows.append(z)
if rows:verify(rows)
assert cases==108 and accepted
print(f'{cases} native schedules, statuses {statuses}; {steps} implicit steps; {signs} exact original-row signs; {exact_steps} exact dynamic roots/{exact_fields} fields via {branches} branch systems; {dense_fields} dense dynamic field checks, {passive_steps} source-free step energy checks; max error {max_error:.17g}, numerical outside {max_outside:.17g}, normalized observed energy defect {max_balance:.17g}, max enclosure width {max_width:.17g}')
