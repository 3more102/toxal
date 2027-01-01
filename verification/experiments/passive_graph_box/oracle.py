import csv,sys,itertools
import numpy as np
from scipy.linalg import solve
from fractions import Fraction as F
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
cases=accepted=withheld=rows_checked=exact_cases=exact_nodes=dense_cases=dense_nodes=0
min_exact_slack=None;max_dense_violation=0.;max_width=0.;max_sample_width=0.;statuses={}
rng=np.random.default_rng(20270101)
def verify(rows):
    global cases,accepted,withheld,rows_checked,exact_cases,exact_nodes,dense_cases,dense_nodes,min_exact_slack,max_dense_violation,max_width,max_sample_width
    kind,n,u,scale,status,attempts,work,fw=rows[0][1:];n=int(n);scale=float(scale);status=int(status)
    cases+=1;statuses[status]=statuses.get(status,0)+1
    if status!=0:
        assert all(len(z)==6 for z in rows if z[0]=='node')
        withheld+=1;return
    accepted+=1
    ns=[z for z in rows if z[0]=='node'];es=[z for z in rows if z[0]=='edge']
    s=[[ff(z[2]),ff(z[3])] for z in ns];q=[[ff(z[4]),ff(z[5])] for z in ns];lo=[ff(z[6]) for z in ns];hi=[ff(z[7]) for z in ns]
    e=[(int(z[1]),int(z[2]),[ff(z[3]),ff(z[4])]) for z in es]
    sf=ff(scale)
    # Python rational row endpoints use direct exact difference independently.
    for i in range(n):
        lower_terms=[max(a*lo[i] for a in s[i])];upper_terms=[min(a*hi[i] for a in s[i])]
        for a,b,g in e:
            if i not in (a,b):continue
            j=b if i==a else a
            lower_terms.append(max(v*(lo[i]-lo[j]) for v in g))
            upper_terms.append(min(v*(hi[i]-hi[j]) for v in g))
        slack=min(q[i][0]-sum(lower_terms),sum(upper_terms)-q[i][1])
        assert slack>=0;rows_checked+=2
        min_exact_slack=slack/sf if min_exact_slack is None else min(min_exact_slack,slack/sf)
    max_width=max(max_width,max(float(b-a) for a,b in zip(lo,hi)))
    # Exhaustive binary corners for n=3, exact Gaussian elimination; at larger
    # size random continuous coupled samples plus all-low/high.
    if n==3:
        for bits in itertools.product((0,1),repeat=2*n+len(e)):
            a=[[F(0)]*n for _ in range(n)];b=[q[i][bits[n+i]] for i in range(n)]
            for i in range(n):a[i][i]=s[i][bits[i]]
            for k,(i,j,g) in enumerate(e):
                v=g[bits[2*n+k]];a[i][i]+=v;a[j][j]+=v;a[i][j]-=v;a[j][i]-=v
            x=exact_solve(a,b)
            assert all(lo[i]<=x[i]<=hi[i] for i in range(n))
            exact_cases+=1;exact_nodes+=n
    sample=[]
    for mix in [np.zeros(2*n+len(e)),np.ones(2*n+len(e)),*rng.random((24,2*n+len(e)))]:
        a=np.zeros((n,n));b=np.zeros(n)
        for i in range(n):
            a[i,i]=float(s[i][0]/sf)+mix[i]*float((s[i][1]-s[i][0])/sf)
            b[i]=float(q[i][0]/sf)+mix[n+i]*float((q[i][1]-q[i][0])/sf)
        for k,(i,j,g) in enumerate(e):
            v=float(g[0]/sf)+mix[2*n+k]*float((g[1]-g[0])/sf);a[i,i]+=v;a[j,j]+=v;a[i,j]-=v;a[j,i]-=v
        x=solve(a,b,assume_a='pos');sample.append(x)
        violation=max(0.,max(float(lo[i])-x[i] for i in range(n)),max(x[i]-float(hi[i]) for i in range(n)))
        max_dense_violation=max(max_dense_violation,violation);assert violation<1e-10
        dense_cases+=1;dense_nodes+=n
    max_sample_width=max(max_sample_width,float(np.max(np.ptp(sample,axis=0))))
rows=[]
for z in csv.reader(open(sys.argv[1])):
    if z[0]=='case' and rows:verify(rows);rows=[]
    rows.append(z)
if rows:verify(rows)
assert cases==144 and accepted>0 and withheld>0
print(f'{cases} boxes; {accepted} certified, {withheld} abstained, status counts {statuses}; {rows_checked} exact row signs; min normalized slack {float(min_exact_slack):.17g}; {exact_cases} exact corner solves/{exact_nodes} fields; {dense_cases} dense continuous samples/{dense_nodes} fields, max numerical outside {max_dense_violation:.17g}; max certified width {max_width:.17g}, largest sampled range {max_sample_width:.17g}')
