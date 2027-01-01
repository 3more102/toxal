import csv,sys,math
from pathlib import Path
from collections import defaultdict
from fractions import Fraction
import mpmath as mp
import numpy as np
mp.mp.dps=100
p=Path(sys.argv[1])
def table(name):
 return [{k:float(v) for k,v in r.items()} for r in csv.DictReader((p/(name+'.csv')).open())]
def group(name,key):
 d=defaultdict(list)
 for r in table(name):d[key(r)].append(r)
 return d
matrix=group('matrix',lambda r:int(r['id']));inputs=group('inputs',lambda r:int(r['id']))
sol=group('solutions',lambda r:(int(r['id']),int(r['method'])))
steps=group('steps',lambda r:int(r['id']))
def F(v):return Fraction(v)
def exact(A,b,x):
 result=[F(z) for z in b]
 for i,j,a in A:result[i]-=F(a)*F(x[j])
 return result
refs={};initial={}
for id,ms in matrix.items():
 bs=inputs[id];n=len(bs);b=[r['b'] for r in bs];x0=[r['x0'] for r in bs]
 A=[(int(r['i']),int(r['j']),r['a']) for r in ms];initial[id]=math.hypot(*[float(x) for x in exact(A,b,x0)])
 if n>3 and all(abs(i-j)<=1 for i,j,a in A):
  # Independent high precision tridiagonal Thomas/LDL with positive pivots.
  diag=[mp.mpf(0)]*n;off=[mp.mpf(0)]*(n-1);y=list(map(mp.mpf,b))
  for i,j,a in A:
   if i==j:diag[i]=mp.mpf(a)
   elif i==j+1:off[j]=mp.mpf(a)
  for i in range(1,n):
   assert diag[i-1]>0
   l=off[i-1]/diag[i-1];diag[i]-=l*off[i-1];y[i]-=l*y[i-1]
  assert diag[-1]>0
  y[-1]/=diag[-1]
  for i in range(n-2,-1,-1):y[i]=(y[i]-off[i]*y[i+1])/diag[i]
  ref=y
 else:
  dense=mp.matrix(n,n)
  for i,j,a in A:dense[i,j]=mp.mpf(a)
  scale=max(abs(v) for v in dense)
  try: mp.cholesky(dense/scale)
  except ValueError: raise ValueError(f"independent SPD test failed for {id}")
  ref=mp.lu_solve(dense/scale,mp.matrix(b)/scale)
 refs[id]=(A,b,ref)
rows=[];exact_components=0;false_legacy=0;passes=[0,0];max_norm_err=0;max_forward=0
for r in table('summary'):
 id,m=int(r['id']),int(r['method']);A,b,ref=refs[id];data=sol[id,m];x=[q['x'] for q in data]
 er=exact(A,b,x);rounded=[float(z) for z in er]
 for q,v in zip(data,rounded):assert q['exact_residual']==v,(id,m,q,v);exact_components+=1
 norm=math.hypot(*rounded);ret=r['exact_final'];scale=max(norm,ret,5e-324)
 delta=abs(norm-ret)/scale;max_norm_err=max(max_norm_err,delta);assert delta<3e-15
 exact_pass=norm<=r['target']*(1+2e-15)
 if m==1:
  assert abs(r['reported_initial']-initial[id])/max(initial[id],5e-324)<3e-15
  assert abs(r['reported_final']-norm)/max(norm,5e-324)<3e-15
  assert bool(r['converged'])==exact_pass,(id,r,norm)
  ss=steps[id];prev=initial[id]
  for s in ss:
   assert abs(prev-s['previous'])/max(prev,5e-324)<3e-15
   if s['accepted']:
    assert s['after']<prev or s['after']<=r['target'];assert 0<s['alpha']<=1
    prev=s['after']
  assert abs(prev-norm)/max(norm,5e-324)<3e-15
  assert sum(s['inner_iterations'] for s in ss)==r['iterations']
  assert sum(s['trials'] for s in ss)+1==r['exact_evaluations']
  assert bool(r['converged'])==(r['status']==0)
 elif r['converged'] and not exact_pass:false_legacy+=1
 passes[m]+=int(r['converged'])
 # high precision forward error, rather than comparing rounded x to a
 # rounded ill-conditioned reference (which can hide tiny differences).
 rel=float(mp.norm(mp.matrix([mp.mpf(v) for v in x])-mp.matrix(ref))/mp.norm(ref))
 if m==1 and r['converged']:max_forward=max(max_forward,rel)
 rows.append([id,r['n'],r['kind'],m,r['converged'],r['status'],r['iterations'],r['target'],r['reported_final'],norm,exact_pass,rel])
assert rows[0][4] and not rows[0][10] and not rows[1][4]
assert rows[2][4] and not rows[2][10] and rows[3][4] and rows[3][11]==0
with (p/'independent.csv').open('w') as f:
 w=csv.writer(f);w.writerow(['id','n','kind','method','native_converged','status','inner_iterations','target','native_reported_residual','independent_fused_residual','exact_gate_pass','high_precision_forward_relative_error']);w.writerows(rows)
print('SPD matrices independently Cholesky/LDL checked',len(refs),'exact rational residual components',exact_components,'native convergence counts',passes,'legacy false convergence under exact gate',false_legacy,'max reported exact norm discrepancy',max_norm_err,'max qualified refined forward relative error',max_forward)
