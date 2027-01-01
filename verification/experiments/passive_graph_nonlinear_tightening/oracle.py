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
cases=accepted=withheld=signs=exact_cases=exact_fields=branch_checks=dense_cases=dense_fields=0
max_outside=max_width=max_sample_range=max_initial_width=max_reduction=0.;statuses={};rescues=cuts=improved=0
rng=np.random.default_rng(714)
def verify(rows):
    global cases,accepted,withheld,signs,exact_cases,exact_fields,branch_checks,dense_cases,dense_fields,max_outside,max_width,max_sample_range,max_initial_width,max_reduction,rescues,cuts,improved
    kind,n,width,scale,initial_status,status,rescue,proposals,sweeps,rowchecks,certwork,cutcount=rows[0][1:];n=int(n);status=int(status);sf=ff(scale)
    cases+=1;statuses[status]=statuses.get(status,0)+1
    ns=[z for z in rows if z[0]=='node'];es=[z for z in rows if z[0]=='edge']
    if status!=0:
        assert all(len(z)==10 for z in ns);withheld+=1;return
    accepted+=1;rescues+=int(rescue)
    s=[[ff(z[2])/sf,ff(z[3])/sf] for z in ns];h=[[ff(z[4])/sf,ff(z[5])/sf] for z in ns];t=[[ff(z[6]),ff(z[7])] for z in ns];q=[[ff(z[8])/sf,ff(z[9])/sf] for z in ns]
    initial_lo=[ff(z[10]) for z in ns];initial_hi=[ff(z[11]) for z in ns];lo=[ff(z[12]) for z in ns];hi=[ff(z[13]) for z in ns];e=[(int(z[1]),int(z[2]),[ff(z[3])/sf,ff(z[4])/sf]) for z in es]
    def row(i,x,lower):
        op=max if lower else min
        f=op(v*x[i] for v in s[i])+op(v*max(x[i]-w,F(0)) for v in h[i] for w in t[i])-q[i][0 if lower else 1]
        for j,k,g in e:
            if i not in (j,k):continue
            p=k if i==j else j
            f+=op(v*(x[i]-x[p]) for v in g)
        return f<=0 if lower else f>=0
    a=initial_lo[:];b=initial_hi[:]
    for i in range(n):
        assert row(i,a,True) and row(i,b,False) and a[i]<=b[i];signs+=2
    count=0
    for z in rows:
        if z[0]!='cut':continue
        i,lower=int(z[1]),int(z[2]);v=ff(z[3])
        if lower:assert a[i]<v<=b[i];a[i]=v;assert row(i,a,True)
        else:assert a[i]<=v<b[i];b[i]=v;assert row(i,b,False)
        count+=1;cuts+=1
    assert count==int(cutcount) and a==lo and b==hi
    for i in range(n):
        assert row(i,a,True) and row(i,b,False) and a[i]<=b[i];signs+=2
    iw=max(b-a for a,b in zip(initial_lo,initial_hi));fw=max(b-a for a,b in zip(lo,hi))
    assert fw<=iw
    if fw<iw:improved+=1
    max_initial_width=max(max_initial_width,float(iw));max_width=max(max_width,float(fw))
    if iw>0:max_reduction=max(max_reduction,float(1-fw/iw))
    # Exact simultaneous corner enumeration on all certified two-node boxes.
    if n==2:
        for bits in itertools.product((0,1),repeat=4*n+len(e)):
            aa=[[F(0)]*n for _ in range(n)];bb=[q[i][bits[3*n+i]] for i in range(n)]
            hh=[h[i][bits[n+i]] for i in range(n)];tt=[t[i][bits[2*n+i]] for i in range(n)]
            for i in range(n):aa[i][i]=s[i][bits[i]]
            for k,(i,j,g) in enumerate(e):
                v=g[bits[4*n+k]];aa[i][i]+=v;aa[j][j]+=v;aa[i][j]-=v;aa[j][i]-=v
            valid=[]
            for mask in itertools.product((0,1),repeat=n):
                m=[r[:] for r in aa];b=bb[:]
                for i,act in enumerate(mask):
                    if act:m[i][i]+=hh[i];b[i]+=hh[i]*tt[i]
                x=exact_solve(m,b);branch_checks+=1
                if all(x[i]>=tt[i] if act else x[i]<=tt[i] for i,act in enumerate(mask)):valid.append(x)
            assert valid and all(v==valid[0] for v in valid)
            assert all(lo[i]<=valid[0][i]<=hi[i] for i in range(n));exact_cases+=1;exact_fields+=n
    sample=[]
    for mix in rng.random((12,4*n+len(e))):
        a=np.zeros((n,n));b=np.zeros(n);hh=np.zeros(n);tt=np.zeros(n)
        def blend(p,j):return float(p[0])+mix[j]*float(p[1]-p[0])
        for i in range(n):a[i,i]=blend(s[i],i);hh[i]=blend(h[i],n+i);tt[i]=blend(t[i],2*n+i);b[i]=blend(q[i],3*n+i)
        for k,(i,j,g) in enumerate(e):
            v=blend(g,4*n+k);a[i,i]+=v;a[j,j]+=v;a[i,j]-=v;a[j,i]-=v
        def fun(x):return .5*x@a@x+.5*hh@np.maximum(x-tt,0)**2-b@x
        def grad(x):return a@x+hh*np.maximum(x-tt,0)-b
        p=minimize(fun,np.zeros(n),jac=grad,method='BFGS',options={'gtol':1e-10})
        v=root(grad,p.x,tol=1e-11).x;assert np.max(abs(grad(v)))<1e-8
        err=max(0.,max(float(lo[i])-v[i] for i in range(n)),max(v[i]-float(hi[i]) for i in range(n)))
        max_outside=max(max_outside,err);assert err<1e-8;sample.append(v);dense_cases+=1;dense_fields+=n
    max_sample_range=max(max_sample_range,float(np.max(np.ptp(sample,axis=0))))
rows=[]
for z in csv.reader(open(sys.argv[1])):
    if z[0]=='case' and rows:verify(rows);rows=[]
    rows.append(z)
if rows:verify(rows)
assert cases==108 and accepted and cuts and rescues and improved
print(f'{cases} native nonlinear tightening cases, statuses {statuses}; {rescues} rescued, {improved} tighter max-width, {cuts} independently exact replayed cuts, {signs} initial/final row checks; {exact_cases} exact corner nonlinear roots/{exact_fields} fields via {branch_checks} branch systems; {dense_cases} continuous dense roots/{dense_fields} fields, max outside {max_outside:.17g}; largest initial width {max_initial_width:.17g}, tightened width {max_width:.17g}, maximum width reduction {max_reduction:.9g}, largest sampled range {max_sample_range:.17g}')
