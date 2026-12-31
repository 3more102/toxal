import sys, csv, math
from pathlib import Path
from collections import defaultdict
from scipy.integrate import quad
import numpy as np
p=Path(sys.argv[1])
rows=list(csv.DictReader((p/'states.csv').open()))
groups=defaultdict(list)
for row in rows:
    r={k:float(v) for k,v in row.items()}
    groups[int(r['law']),int(r['n'])].append(r)
def exact(a,b,model):
    if not model: return b/2+2*a/math.pi**3
    # inverse of F(u)=u+u^3/3: u=2*sinh(asinh(3F/2)/3).
    return quad(lambda x: 2*math.sinh(math.asinh(1.5*((b+b**3/3)*x+a/math.pi**2*math.sin(math.pi*x)))/3),0,1,epsabs=1e-13)[0]
def moments(rs, ref=False):
    tot=sum(r['weight'] for r in rs); points=[];pairs=[]
    for r in rs:
        w=r['weight']/tot;p=r['p'];a=r['amplitude'];b=r['boundary']
        l=exact(a,b,False) if ref else r['linear']
        n=exact(a,b,True) if ref else r['nonlinear']
        if w==0:continue
        for m,y in [(1-p,l),(p,n)]:
            if m:points.append((w*m,y))
        pairs.append((w,a,b,(1-p)*l+p*n))
    mean=sum(w*y for w,y in points);v=sum(w*(y-mean)**2 for w,y in points)
    var_pairs=sum(w*(y-mean)**2 for w,a,b,y in pairs)
    def marginal(i):
        groups=defaultdict(list)
        for x in pairs:groups[x[i]].append(x)
        return sum((sum(x[0]*x[3] for x in g)/sum(x[0] for x in g)-mean)**2*sum(x[0] for x in g) for g in groups.values())
    va,vb=marginal(1),marginal(2)
    return np.array([mean,v,v-var_pairs,var_pairs,(va+var_pairs-vb)/2,(vb+var_pairs-va)/2])
# Deduplicate coarse/fine repeated states, require same outputs.
for key,rs in groups.items():
    if len(rs)==18: assert rs[:9]==rs[9:],key
    assert len(rs) in [9,18]
    groups[key]=rs[:9]
checks=[]; max_m=0;max_mesh=0;max_state={};native=0
for key,rs in groups.items():
    e=[]
    for r in rs:
      for model,k in [(False,'linear'),(True,'nonlinear')]:
        if r[k+'_evaluated']:
            err=abs(r[k]-exact(r['amplitude'],r['boundary'],model));e.append(err)
            assert r[k+'_residual']<1e-7
            native+=1
        else: assert r['weight']==0 or (r['p']==0 if model else r['p']==1)
    max_state[key]=max(e)
for s in csv.DictReader((p/'moments.csv').open()):
    law,n=int(s['law']),int(s['n']);rs=groups[law,n];cs=groups[law,n//2]
    m=moments(rs);ref=moments(rs,True)
    y=np.array([float(s[k]) for k in ('mean','variance','model','input','source_shapley','boundary_shapley')])
    d=max(abs(y-m));max_m=max(max_m,d); assert d<1e-12
    w=sum(r['weight'] for r in rs);vals=[]
    for r,c in zip(rs,cs):
        for prob,k in [(1-r['p'],'linear'),(r['p'],'nonlinear')]:
            if r['weight']*prob:vals.append((r['weight']*prob/w,r[k]-c[k]))
    delta=[sum(w*d for w,d in vals),math.sqrt(sum(w*d*d for w,d in vals)),max(abs(d) for w,d in vals)]
    error=max(abs(d-float(s[k])) for d,k in zip(delta,['signed_change','rms_change','max_change']))
    max_mesh=max(max_mesh,error);assert error<1e-12
    checks.append([law,n,*y,*ref,max_state[law,n],float(s['rms_change']),d,error])
for law in range(4):
    assert max_state[law,64]<max_state[law,8]/20
with (p/'independent.csv').open('w') as f:
    writer=csv.writer(f);writer.writerow(['law','n','mean','variance','model','input','source','boundary','ref_mean','ref_variance','ref_model','ref_input','ref_source','ref_boundary','max_state_continuum_error','rms_mesh_change','moment_check','mesh_check']);writer.writerows(checks)
print('unique mesh model solutions',native,'native records incl repeat',sum(int(r['linear_evaluated'])+int(r['nonlinear_evaluated']) for r in rows),'probability moment error',max_m,'mesh discrepancy error',max_mesh)
print('coarse/fine maximum errors',[(l,max_state[l,8],max_state[l,64]) for l in range(4)])
