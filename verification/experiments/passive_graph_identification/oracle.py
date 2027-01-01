from fractions import Fraction as F
import csv,sys
import numpy as np
from scipy.linalg import lstsq
def ff(v):return F.from_float(float(v))
def exact_eliminate(a,b):
    """Exact rank and consistent solution (if unique). Different pivot path."""
    m=len(a);n=len(a[0]);a=[row[:]+[q] for row,q in zip(a,b)];r=0;piv=[]
    for j in range(n):
        k=next((i for i in range(r,m) if a[i][j]),None)
        if k is None:continue
        a[r],a[k]=a[k],a[r];v=a[r][j];a[r]=[x/v for x in a[r]]
        for i in range(m):
            if i!=r and a[i][j]:
                v=a[i][j];a[i]=[x-v*y for x,y in zip(a[i],a[r])]
        piv.append(j);r+=1
    consistent=all(not any(row[:-1]) and row[-1]==0 for row in a[r:])
    return r,[a[i][-1] for i in range(n)] if r==n and consistent else None
cases=available=rank_unknown=residual=nonpassive=exact_rank=exact_params=dense_checks=0
maxerr=0.;max_exact=0.;statuses={}
def verify(rows):
    global cases,available,rank_unknown,residual,nonpassive,exact_rank,exact_params,dense_checks,maxerr,max_exact
    kind,n,mode,scale,status,mrank,nrank,prime,cond,rr,work=rows[0][1:];n=int(n);mode=int(mode);status=int(status);mrank=int(mrank);prime=int(prime);sf=ff(scale)
    es=[z for z in rows if z[0]=='edge'];ss=[z for z in rows if z[0]=='sink'];obs=[z for z in rows if z[0]=='obs']
    k=len(es)+len(ss);m=len(obs);x=[[F(0)]*n for _ in range(m//n)];q=[F(0)]*m
    for z in obs:
        j,i=int(z[1]),int(z[2]);x[j][i]=ff(z[3])/sf;q[j*n+i]=ff(z[4])/sf
    a=[[F(0)]*k for _ in range(m)]
    for t,v in enumerate(x):
        for j,z in enumerate(es):
            i,h=int(z[1]),int(z[2]);a[t*n+i][j]=v[i]-v[h];a[t*n+h][j]=v[h]-v[i]
        for j,z in enumerate(ss):i=int(z[1]);a[t*n+i][len(es)+j]=v[i]
    rank,theta=exact_eliminate(a,q);exact_rank+=1;assert mrank<=rank
    if prime:assert mrank==k and rank==k
    ad=np.array(a,dtype=float);qd=np.array(q,dtype=float);ls,_,nr,_=lstsq(ad,qd)
    assert nr==rank
    if status==0:
        available+=1;assert theta is not None and rank==k
        native=[ff(z[4]) for z in es]+[ff(z[3]) for z in ss]
        errors=[float(abs(v-z)) for v,z in zip(native,theta)];exact_params+=k;max_exact=max(max_exact,*errors)
        maxerr=max(maxerr,max(abs(np.array(native,dtype=float)-ls)));dense_checks+=k
        assert max(errors)<1e-10 and np.max(abs(np.array(native,dtype=float)-ls))<1e-10
    else:
        assert all(len(z)==4 for z in es) and all(len(z)==3 for z in ss)
        if status==1:rank_unknown+=1;assert rank<k
        elif status==3:residual+=1;assert theta is None
        elif status==4:nonpassive+=1;assert theta is not None and any(v<0 for v in theta)
        else:raise AssertionError(status)
    cases+=1;statuses[status]=statuses.get(status,0)+1
rows=[]
for z in csv.reader(open(sys.argv[1])):
    if z[0]=='case' and rows:verify(rows);rows=[]
    rows.append(z)
if rows:verify(rows)
assert cases==144 and available and rank_unknown and residual and nonpassive
print(f'{cases} native inverse identification runs; statuses {statuses}; {exact_rank} exact rational rank checks; {exact_params} exact parameter checks max error {max_exact:.17g}; {dense_checks} independent SVD/least squares parameter checks max error {maxerr:.17g}')
