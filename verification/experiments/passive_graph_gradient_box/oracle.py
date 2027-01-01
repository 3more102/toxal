from fractions import Fraction as F
import csv,sys,itertools
import numpy as np
from scipy.linalg import solve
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
cases=accepted=withheld=signs=algebra_checks=exact_cases=exact_params=dense_cases=dense_params=0
max_outside=max_gradient_width=0.;statuses={}
rng=np.random.default_rng(707)
def verify(rows):
    global cases,accepted,withheld,signs,algebra_checks,exact_cases,exact_params,dense_cases,dense_params,max_outside,max_gradient_width
    hrow=rows[0];kind,n,width,scale,status,pr,ar,pc,ac,vw=hrow[1:11];n=int(n);status=int(status);sf=ff(scale);cases+=1;statuses[status]=statuses.get(status,0)+1
    ns=[z for z in rows if z[0]=='node'];es=[z for z in rows if z[0]=='edge']
    if status!=0:
        assert len(hrow)==11 and all(len(z)==7 for z in ns);withheld+=1;return
    accepted+=1
    s=[[ff(z[2])/sf,ff(z[3])/sf] for z in ns];q=[[ff(z[4])/sf,ff(z[5])/sf] for z in ns];c=[ff(z[6]) for z in ns]
    xl=[ff(z[7]) for z in ns];xu=[ff(z[8]) for z in ns];yl=[ff(z[9])*sf for z in ns];yu=[ff(z[10])*sf for z in ns]
    sd=[[ff(z[11])*sf,ff(z[12])*sf] for z in ns];qd=[[ff(z[13])*sf,ff(z[14])*sf] for z in ns]
    e=[(int(z[1]),int(z[2]),[ff(z[3])/sf,ff(z[4])/sf]) for z in es];ed=[[ff(z[5])*sf,ff(z[6])*sf] for z in es];goal=[ff(hrow[11]),ff(hrow[12])]
    # Independently verify exact state enclosure rows and all extremal
    # interval-product corners of resulting algebraic derivative boxes.
    def witness(lo,hi,b):
        global signs
        for i in range(n):
            l=max(v*lo[i] for v in s[i]);h=min(v*hi[i] for v in s[i])
            for j,k,g in e:
                if i not in (j,k):continue
                p=k if i==j else j;l+=max(v*(lo[i]-lo[p]) for v in g);h+=min(v*(hi[i]-hi[p]) for v in g)
            assert l<=b[i][0] and h>=b[i][1];signs+=2
    witness(xl,xu,q);witness(yl,yu,[[v,v] for v in c])
    for i in range(n):
        a=[-x*y for x in (xl[i],xu[i]) for y in (yl[i],yu[i])]
        assert sd[i][0]<=min(a)<=max(a)<=sd[i][1] and qd[i]==[yl[i],yu[i]];algebra_checks+=6
    for k,(i,j,g) in enumerate(e):
        a=[-x*y for x in (xl[i]-xu[j],xu[i]-xl[j]) for y in (yl[i]-yu[j],yu[i]-yl[j])]
        assert ed[k][0]<=min(a)<=max(a)<=ed[k][1];algebra_checks+=4
    assert goal[0]<=sum(min(v*a,v*b) for v,a,b in zip(c,xl,xu))
    assert goal[1]>=sum(max(v*a,v*b) for v,a,b in zip(c,xl,xu));algebra_checks+=2
    max_gradient_width=max(max_gradient_width,max(float(v[1]-v[0]) for v in sd+qd+ed))
    # Exhaustive simultaneous endpoint combinations for n=2, selected
    # deterministic joint endpoints for n=3; exact rational primal and dual.
    if n<=3:
        choices=itertools.product((0,1),repeat=2*n+len(e)) if n==2 else rng.integers(0,2,size=(24,2*n+len(e)))
        for bits in choices:
            a=[[F(0)]*n for _ in range(n)];b=[q[i][bits[n+i]] for i in range(n)]
            for i in range(n):a[i][i]=s[i][bits[i]]
            for k,(i,j,g) in enumerate(e):
                v=g[bits[2*n+k]];a[i][i]+=v;a[j][j]+=v;a[i][j]-=v;a[j][i]-=v
            x=exact_solve(a,b);y=exact_solve(a,c)
            d=[-x[i]*y[i] for i in range(n)]+y+[-(x[i]-x[j])*(y[i]-y[j]) for i,j,g in e]+[sum(v*z for v,z in zip(c,x))]
            assert all(a<=v<=b for v,(a,b) in zip(d,sd+qd+ed+[goal]));exact_cases+=1;exact_params+=len(d)
    for mix in rng.random((16,2*n+len(e))):
        a=np.zeros((n,n));b=np.zeros(n)
        def blend(p,k):return float(p[0])+mix[k]*float(p[1]-p[0])
        for i in range(n):a[i,i]=blend(s[i],i);b[i]=blend(q[i],n+i)
        for k,(i,j,g) in enumerate(e):
            v=blend(g,2*n+k);a[i,i]+=v;a[j,j]+=v;a[i,j]-=v;a[j,i]-=v
        x=solve(a,b,assume_a='pos');y=solve(a,np.array(c,dtype=float),assume_a='pos')
        d=list(-x*y)+list(y)+[-(x[i]-x[j])*(y[i]-y[j]) for i,j,g in e]+[np.array(c,dtype=float)@x]
        outside=max([0.]+[max(float(a)-v,v-float(b)) for v,(a,b) in zip(d,sd+qd+ed+[goal])])
        max_outside=max(max_outside,outside);assert outside<1e-9;dense_cases+=1;dense_params+=len(d)
rows=[]
for z in csv.reader(open(sys.argv[1])):
    if z[0]=='case' and rows:verify(rows);rows=[]
    rows.append(z)
if rows:verify(rows)
assert cases==108 and accepted
print(f'{cases} native gradient boxes statuses {statuses}; {signs} exact rational state row signs, {algebra_checks} exact derivative enclosure algebra checks; {exact_cases} exact joint parameter pairs/{exact_params} gradient-goal checks; {dense_cases} dense continuous pairs/{dense_params} checks, numerical outside {max_outside:.17g}, max normalized gradient width {max_gradient_width:.17g}')
