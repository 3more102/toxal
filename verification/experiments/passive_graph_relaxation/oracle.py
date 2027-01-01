from fractions import Fraction as F
import csv,sys
import numpy as np
from scipy.linalg import eigh
def ff(x):return F.from_float(float(x))
cases=accepted=wide=withheld=witnesses=ratios=component_checks=exact_eigs=0
max_outside=max_width=0.;statuses={};max_iterations=0
def verify(rows):
    global cases,accepted,wide,withheld,witnesses,ratios,component_checks,exact_eigs,max_outside,max_width,max_iterations
    z=rows[0];kind,n,contrast,scale,status,components,it,work,fw=z[1:10];n=int(n);status=int(status);sf=ff(scale)
    cases+=1;statuses[status]=statuses.get(status,0)+1;max_iterations=max(max_iterations,int(it))
    c=[ff(x[2])/sf for x in rows if x[0]=='node'];s=[ff(x[3])/sf for x in rows if x[0]=='node'];es=[(int(x[1]),int(x[2]),ff(x[3])/sf) for x in rows if x[0]=='edge']
    a=[[F(0)]*n for _ in range(n)];adj=[[] for _ in range(n)]
    for i in range(n):a[i][i]=s[i]
    for i,j,g in es:a[i][i]+=g;a[j][j]+=g;a[i][j]-=g;a[j][i]-=g;adj[i].append(j);adj[j].append(i)
    comps=[];seen=set()
    for i in range(n):
        if i in seen:continue
        stack=[i];seen.add(i);group=[]
        while stack:
            j=stack.pop();group.append(j)
            for k in adj[j]:
                if k not in seen:seen.add(k);stack.append(k)
        comps.append(group)
    assert len(comps)==int(components)
    comp_rows={(int(v[1]),int(v[2])):(ff(v[3]),ff(v[4])) for v in rows if v[0]=='component'}
    hist=[]
    for v in rows:
        if v[0]!='witness':continue
        k=int(v[1]);lo,hi=ff(v[2]),ff(v[3]);w=list(map(ff,v[4:]));assert len(w)==n and min(w)>0
        vals=[sum(x*y for x,y in zip(a[i],w))/(c[i]*w[i]) for i in range(n)]
        cc=[]
        for j,group in enumerate(comps):
            l,h=comp_rows[(k,j)]
            assert l<=max(F(0),min(vals[i] for i in group)) and h>=max(vals[i] for i in group)
            cc.append((l,h));component_checks+=1
        assert lo==min(v[0] for v in cc) and hi==min(v[1] for v in cc)
        hist.append((lo,hi));witnesses+=1;ratios+=n
    assert len(hist)==int(it)
    if status not in (0,1):
        assert len(z)==10;withheld+=1;return
    accepted+=1;wide+=status==1
    lo,hi,tl,th=map(ff,z[10:14]);assert lo==max(h[0] for h in hist) and hi==min(h[1] for h in hist)
    assert 0<lo<=hi and tl<=1/hi<=1/lo<=th
    max_width=max(max_width,float((hi-lo)/hi))
    if n==2:
        # Exact characteristic polynomial λ roots for generalized 2x2.
        # Each component minimum: test quadratic sign before its vertex.
        if len(comps)==2:
            exact=min(s[i]/c[i] for i in range(n));assert lo<=exact<=hi
        else:
            A=c[0]*c[1];B=a[0][0]*c[1]+a[1][1]*c[0];C=a[0][0]*a[1][1]-a[0][1]*a[1][0];vertex=B/(2*A)
            poly=lambda t:A*t*t-B*t+C
            assert lo<=vertex and poly(lo)>=0 and (hi>=vertex or poly(hi)<=0)
        exact_eigs+=1
    aa=np.array(a,dtype=float);cc=np.diag(np.array(c,dtype=float))
    v=eigh(aa,cc,eigvals_only=True)[0]
    outside=max(0.,float(lo)-v,v-float(hi));max_outside=max(max_outside,outside)
    assert outside<1e-10*max(1,abs(v))
rows=[]
for z in csv.reader(open(sys.argv[1])):
    if z[0]=='case' and rows:verify(rows);rows=[]
    rows.append(z)
if rows:verify(rows)
assert cases==144 and accepted
print(f'{cases} native generalized graph cases, statuses {statuses}; {witnesses} positive witnesses, {ratios} exact rational row quotients, {component_checks} component intervals, {exact_eigs} exact 2-node eigenvalue comparisons; {accepted} dense generalized eigen references, numerical outside {max_outside:.17g}; max relative width {max_width:.17g}, max iterations {max_iterations}')
