from fractions import Fraction as F
import csv,sys,itertools
import numpy as np
from scipy.linalg import solve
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
cases=direct_count=accepted=rescued=improved=withheld=proof_nodes=leaves=signs=splits=exact_cases=exact_fields=dense_cases=dense_fields=0
max_shrink=0.;max_ratio=0.;max_outside=0.
rng=np.random.default_rng(707)
def verify(rows):
    global cases,direct_count,accepted,rescued,improved,withheld,proof_nodes,leaves,signs,splits,exact_cases,exact_fields,dense_cases,dense_fields,max_shrink,max_ratio,max_outside
    kind,n,width,scale,dstat,status,attempts,certs,leaf_count,discarded,vw,fw,limit=rows[0][1:];n=int(n);sf=ff(scale);dstat=int(dstat);status=int(status)
    cases+=1
    ns=[z for z in rows if z[0]=='node'];es=[z for z in rows if z[0]=='edge']
    s=[list(map(ff,z[2:4])) for z in ns];q=[list(map(ff,z[4:6])) for z in ns];e=[(int(z[1]),int(z[2]),list(map(ff,z[3:5]))) for z in es]
    direct_count+=dstat==0
    if status!=0:
        assert dstat!=0 and not any(z[0]=='proof' for z in rows)
        assert all(len(z)==8 for z in ns)
        withheld+=1;return
    accepted+=1;rescued+=dstat!=0
    lo=[ff(z[8]) for z in ns];hi=[ff(z[9]) for z in ns]
    proofs={int(z[1]):list(z[2:]) for z in rows if z[0]=='proof'}
    bounds={j:{} for j in proofs}
    for z in rows:
        if z[0]=='bound':bounds[int(z[1])][int(z[2])]=(ff(z[3]),ff(z[4]))
    seen=set()
    def cert(a,b):
        global signs
        for i in range(n):
            l=max(v*a[i] for v in s[i]);h=min(v*b[i] for v in s[i])
            for j,k,g in e:
                if i not in (j,k):continue
                t=k if i==j else j
                l+=max(v*(a[i]-a[t]) for v in g);h+=min(v*(b[i]-b[t]) for v in g)
            assert l<=q[i][0] and h>=q[i][1] and a[i]<=b[i]
            signs+=2
    def walk(j):
        global splits,leaves
        assert j in proofs and j not in seen;seen.add(j)
        st,k,i,m,l,r=proofs[j];st,k,i,l,r=int(st),int(k),int(i),int(l),int(r)
        own=None
        if st==0:
            a=[bounds[j][t][0] for t in range(n)];b=[bounds[j][t][1] for t in range(n)];cert(a,b);own=(a,b)
        else:assert not bounds[j]
        if l not in proofs:
            assert r not in proofs and own is not None;leaves+=1;return own,1
        assert r in proofs and l!=r
        interval=s[i] if k==0 else e[i][2] if k==1 else q[i]
        v=ff(m);original=interval[:];assert original[0]<v<original[1]
        interval[1]=v;(a,b),nl=walk(l);interval[:]=original
        interval[0]=v;(c,d),nr=walk(r);interval[:]=original
        splits+=1
        aa=[min(x,y) for x,y in zip(a,c)];bb=[max(x,y) for x,y in zip(b,d)]
        if own:aa=[max(x,y) for x,y in zip(aa,own[0])];bb=[min(x,y) for x,y in zip(bb,own[1])]
        return (aa,bb),nl+nr
    (a,b),lc=walk(0);assert seen==set(proofs) and lc==int(leaf_count) and a==lo and b==hi
    proof_nodes+=len(seen)
    if dstat==0:
        dl=[ff(z[6]) for z in ns];dh=[ff(z[7]) for z in ns]
        assert all(dl[i]<=lo[i]<=hi[i]<=dh[i] for i in range(n))
        original=max(b-a for a,b in zip(dl,dh));new=max(b-a for a,b in zip(lo,hi))
        if new<original:improved+=1;max_shrink=max(max_shrink,float(1-new/original))
        if original>0:max_ratio=max(max_ratio,float(new/original))
    if n<=3:
        for bits in itertools.product((0,1),repeat=2*n+len(e)):
            aa=[[F(0)]*n for _ in range(n)];bb=[q[i][bits[n+i]] for i in range(n)]
            for i in range(n):aa[i][i]=s[i][bits[i]]
            for k,(i,j,g) in enumerate(e):
                v=g[bits[2*n+k]];aa[i][i]+=v;aa[j][j]+=v;aa[i][j]-=v;aa[j][i]-=v
            x=exact_solve(aa,bb);assert all(lo[i]<=x[i]<=hi[i] for i in range(n));exact_cases+=1;exact_fields+=n
    for mix in rng.random((16,2*n+len(e))):
        aa=np.zeros((n,n));bb=np.zeros(n)
        for i in range(n):
            aa[i,i]=float(s[i][0]/sf)+mix[i]*float((s[i][1]-s[i][0])/sf)
            bb[i]=float(q[i][0]/sf)+mix[n+i]*float((q[i][1]-q[i][0])/sf)
        for k,(i,j,g) in enumerate(e):
            v=float(g[0]/sf)+mix[2*n+k]*float((g[1]-g[0])/sf)
            aa[i,i]+=v;aa[j,j]+=v;aa[i,j]-=v;aa[j,i]-=v
        x=solve(aa,bb,assume_a='pos');err=max(0.,max(float(lo[i])-x[i] for i in range(n)),max(x[i]-float(hi[i]) for i in range(n)))
        max_outside=max(max_outside,err);assert err<1e-10;dense_cases+=1;dense_fields+=n
rows=[]
for z in csv.reader(open(sys.argv[1])):
    if z[0]=='case' and rows:verify(rows);rows=[]
    rows.append(z)
if rows:verify(rows)
assert cases==108 and accepted and rescued and improved
print(f'{cases} native boxes: direct {direct_count}, cover {accepted}, rescued {rescued}, tightened max-width {improved}, withheld {withheld}; {proof_nodes} proof nodes, {splits} exact closed splits, {leaves} leaves, {signs} exact row signs; {exact_cases} exact corner solves/{exact_fields} fields, {dense_cases} dense samples/{dense_fields} fields; max shrink {max_shrink:.9g}, max retained width ratio {max_ratio:.9g}, max numerical outside {max_outside:.17g}')
