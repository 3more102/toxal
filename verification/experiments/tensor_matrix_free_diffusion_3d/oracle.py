import csv,sys,math
from pathlib import Path
from collections import defaultdict
from fractions import Fraction
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve
import mpmath as mp
mp.mp.dps=80
p=Path(sys.argv[1])
def rows(name):
 return [{k:float(v) for k,v in r.items()} for r in csv.DictReader((p/(name+'.csv')).open())]
def grouped(name):
 d=defaultdict(list)
 for x in rows(name):d[int(x['n']),int(x['case'])].append(x)
 return d
nodes=grouped('nodes');cells=grouped('cells');summary=grouped('summary');solutions=grouped('solutions')
checks=[];max_action=max_sol=max_res=0;max_hp=0
for key,rs in nodes.items():
 n,c=key;P=np.array([[r['x'],r['y'],r['z']] for r in rs]);u=np.array([r['field'] for r in rs]);reported=np.array([r['action'] for r in rs]);b=np.array([r['load'] for r in rs]);free=np.flatnonzero([not r['fixed'] for r in rs])
 ii=[];jj=[];vv=[];hp=[mp.mpf(0) for _ in P]
 for t in cells[key]:
  ids=[int(t[k]) for k in ['a','b','c','d']];points=P[ids]
  B=np.column_stack([np.ones(4),points]);V=abs(np.linalg.det(B))/6;G=np.linalg.inv(B)[1:,:]
  K=np.array([[t['xx'],t['xy'],t['xz']],[t['xy'],t['yy'],t['yz']],[t['xz'],t['yz'],t['zz']]])
  local=V*(G.T@K@G);b[ids]+=V*t['source']/4
  for i,I in enumerate(ids):
   for j,J in enumerate(ids):ii.append(I);jj.append(J);vv.append(local[i,j])
  # High precision independent direct tensor contraction on every cell of
  # smallest mesh, using actual binary64 node/tensor/field values exactly.
  if n==2:
   BM=mp.matrix([[1,*[mp.mpf(v) for v in P[I]]] for I in ids]);GM=(BM**-1)[1:,:];KM=mp.matrix([[mp.mpf(v) for v in row] for row in K]);VM=abs(mp.det(BM))/6
   q=VM*GM.T*KM*GM*mp.matrix([mp.mpf(u[I]) for I in ids])
   for i,I in enumerate(ids):hp[I]+=q[i]
 A=coo_matrix((vv,(ii,jj)),shape=(len(P),len(P))).tocsr()
 expected=A@u;action=np.linalg.norm(reported-expected)/max(np.linalg.norm(expected),1e-300)
 assert action<1e-12,(key,action);max_action=max(max_action,action)
 if n==2:
  h=np.array([float(v) for v in hp]);err=np.linalg.norm(reported-h)/max(np.linalg.norm(h),1e-300)
  max_hp=max(max_hp,err);assert err<1e-12
 Af=A[free][:,free];x=spsolve(Af,b[free])
 for m in (0,1):
  sol=np.array([r['value'] for r in solutions[key] if r['method']==m]);s=[r for r in summary[key] if r['method']==m][0]
  assert np.max(abs(sol[[i for i in range(len(P)) if i not in free]]))==0
  rel=np.linalg.norm(sol[free]-x)/max(np.linalg.norm(x),1e-300)
  r=np.linalg.norm(Af@sol[free]-b[free]);d=abs(r-s['residual']);max_res=max(max_res,d)
  target=max(1e-12,1e-10*s['initial_residual'])
  roundoff=32*np.finfo(float).eps*np.linalg.norm(abs(Af)@abs(sol[free]))
  if s['converged']:
   assert r<=target+roundoff+1e-13,(key,m,r,target,roundoff)
   assert rel<2e-5,(key,m,rel)
   max_sol=max(max_sol,rel)
  checks.append([n,c,m,s['converged'],s['iterations'],action,r,target,roundoff,rel])
patherr=0;pathcount=0
for r in rows('pathology'):
 f=lambda k:Fraction(r[k])
 K=[[f('xx'),f('xy'),f('xz')],[f('xy'),f('yy'),f('yz')],[f('xz'),f('yz'),f('zz')]]
 g=[f('u'+str(i))-f('u0') for i in (1,2,3)]
 v=[sum(K[i][j]*g[j] for j in range(3))/6 for i in range(3)]
 exact=[-sum(v),*v]
 for i,z in enumerate(exact):
  a=r['a'+str(i)];ref=float(z);err=abs(a-ref)/max(abs(ref),1e-320)
  assert err<3e-15,(int(r['case']),i,a,ref,err)
  patherr=max(patherr,err);pathcount+=1
with (p/'independent.csv').open('w') as f:
 w=csv.writer(f);w.writerow(['n','case','method','converged','iterations','action_sparse_relative_error','independent_residual','target','roundoff_allowance','solution_relative_error']);w.writerows(checks)
print('12 independent sparse operators, 24 native solve checks, 4 high-precision tensor actions covering',sum(len(cells[2,c]) for c in range(4)),'cells; max sparse action error',max_action,'high precision action error',max_hp,'max qualified solution error',max_sol,'max residual difference',max_res,'exact rational pathological components',pathcount,'max relative path error',patherr,'qualified solves',sum(r[3] for r in checks))
