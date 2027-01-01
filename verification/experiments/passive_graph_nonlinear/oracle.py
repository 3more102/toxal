from fractions import Fraction as F
import csv,sys,itertools
import numpy as np
from scipy.optimize import minimize,root
def ff(v):return F.from_float(float(v))
def exact_solve(a,b):
    n=len(b);a=[row[:]+[q] for row,q in zip(a,b)]
    for k in range(n):
        for i in range(k+1,n):
            h=a[i][k]/a[k][k]
            for j in range(k,n+1):a[i][j]-=h*a[k][j]
    x=[F(0)]*n
    for k in range(n-1,-1,-1):x[k]=(a[k][-1]-sum(a[k][j]*x[j] for j in range(k+1,n)))/a[k][k]
    return x
cases=accepted=withheld=signs=exact_cases=exact_fields=active_systems=dense_cases=dense_fields=0
max_error=0.;max_outside=0.;max_residual=0.;max_width=0.;statuses={}
def verify(rows):
    global cases,accepted,withheld,signs,exact_cases,exact_fields,active_systems,dense_cases,dense_fields,max_error,max_outside,max_residual,max_width
    kind,n,gain,scale,status,it,attempts,fw,vw,act,res,width=rows[0][1:];n=int(n);status=int(status);sf=ff(scale)
    cases+=1;statuses[status]=statuses.get(status,0)+1
    ns=[z for z in rows if z[0]=='node'];es=[z for z in rows if z[0]=='edge']
    if status not in (0,1):
        assert all(len(z)==6 for z in ns);withheld+=1;return
    accepted+=1
    a=[[F(0)]*n for _ in range(n)];h=[ff(z[3])/sf for z in ns];t=[ff(z[4]) for z in ns];q=[ff(z[5])/sf for z in ns]
    lo=[ff(z[6]) for z in ns];hi=[ff(z[7]) for z in ns];x=[ff(z[8]) for z in ns]
    for i,z in enumerate(ns):a[i][i]=ff(z[2])/sf
    for z in es:
        i,j=int(z[1]),int(z[2]);g=ff(z[3])/sf
        a[i][i]+=g;a[j][j]+=g;a[i][j]-=g;a[j][i]-=g
    for i in range(n):
        fl=sum(v*y for v,y in zip(a[i],lo))+h[i]*max(lo[i]-t[i],F(0))-q[i]
        fh=sum(v*y for v,y in zip(a[i],hi))+h[i]*max(hi[i]-t[i],F(0))-q[i]
        assert fl<=0 and fh>=0 and lo[i]<=x[i]<=hi[i];signs+=2
    max_width=max(max_width,max(float(b-a) for a,b in zip(lo,hi)))
    # Independent piecewise branch enumeration on small problems exact rational.
    if n<=5:
        valid=[]
        for mask in itertools.product((0,1),repeat=n):
            aa=[r[:] for r in a];bb=q[:]
            for i,v in enumerate(mask):
                if v:aa[i][i]+=h[i];bb[i]+=h[i]*t[i]
            y=exact_solve(aa,bb);active_systems+=1
            if all((y[i]>=t[i]) if v else (y[i]<=t[i]) for i,v in enumerate(mask)):valid.append(y)
        assert valid and all(v==valid[0] for v in valid)
        assert all(lo[i]<=valid[0][i]<=hi[i] for i in range(n));exact_cases+=1;exact_fields+=n
    # Independent convex energy solve, then nonlinear root refinement.
    aa=np.array(a,dtype=float);hh=np.array(h,dtype=float);tt=np.array(t,dtype=float);qq=np.array(q,dtype=float)
    def fun(v):return .5*v@aa@v+.5*hh@np.maximum(v-tt,0)**2-qq@v
    def grad(v):return aa@v+hh*np.maximum(v-tt,0)-qq
    p=minimize(fun,np.zeros(n),jac=grad,method='BFGS',options={'gtol':1e-10})
    rr=root(grad,p.x,tol=1e-11)
    assert np.max(abs(grad(rr.x)))<1e-9
    defect=np.max(abs(grad(np.array(x,dtype=float))));max_residual=max(max_residual,defect)
    error=max(abs(rr.x-np.array(x,dtype=float)));max_error=max(max_error,error);assert error<1e-9
    err=max(0.,max(float(lo[i])-rr.x[i] for i in range(n)),max(rr.x[i]-float(hi[i]) for i in range(n)))
    max_outside=max(max_outside,err);assert err<1e-9;dense_cases+=1;dense_fields+=n
rows=[]
for z in csv.reader(open(sys.argv[1])):
    if z[0]=='case' and rows:verify(rows);rows=[]
    rows.append(z)
if rows:verify(rows)
assert cases==144 and accepted>0
print(f'{cases} nonlinear native cases; status {statuses}; {signs} exact rational row signs; {exact_cases} exact nonlinear roots/{exact_fields} fields via {active_systems} branch systems; {dense_cases} dense convex/root solves/{dense_fields} fields max error {max_error:.17g}, normalized residual {max_residual:.17g}, numerical outside {max_outside:.17g}; max certified absolute width {max_width:.17g}')
