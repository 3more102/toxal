# Independent dense P1 tetrahedron assembly and box partition checks.
import csv,sys,math
import numpy as np
from scipy.linalg import solve
from itertools import product
from collections import defaultdict
rows=defaultdict(list)
for r in csv.DictReader(open(sys.argv[1])):rows[int(r['case'])].append({k:float(v) for k,v in r.items()})
xyz=np.array([[0,0,0],[1,0,0],[0,1,0],[0,0,1],[0,-1,.5]],float)
elts=[[0,1,2,3],[0,1,3,4]]
modes=np.array([[1.,.25],[.5,2.]])
conductance=[];source=[]
for nodes in elts:
 X=np.c_[np.ones(4),xyz[nodes]]
 V=abs(np.linalg.det(X))/6
 grads=np.linalg.inv(X)[1:,:]
 K=np.zeros((5,5));K[np.ix_(nodes,nodes)]=V*grads.T@grads
 q=np.zeros(5);q[nodes]=V/4
 conductance.append(K[3:,3:]);source.append(q[3:])
rng=np.random.default_rng(160117)
checks=0; min_slack=math.inf; split_cases=0; budget_cases=0; max_width=0
for i,leaves in rows.items():
 lo=np.array([.5,.75]);hi=np.array([2.5,2.25])
 if i%4==0:hi=lo.copy()
 if i%4==1:hi[1]=lo[1]
 b=(1+.125*(i%3))*(4*source[0]+8*source[1]);w=np.array([1.,-.75 if i%2 else 1.])
 if len(leaves)>1:split_cases+=1
 if int(leaves[0]['status']) in (1,2):budget_cases+=1
 active=hi>lo; root_volume=np.prod((hi-lo)[active])
 vols=0
 for r in leaves:
  l=np.array([r['x0'],r['y0']]);h=np.array([r['x1'],r['y1']])
  assert np.all(l>=lo) and np.all(h<=hi) and np.all(l<=h)
  vols+=np.prod((h-l)[active])
  max_width=max(max_width,r['j_hi']-r['j_lo'])
  for q in list(product(*zip(l,h)))+[l+(h-l)*rng.random(2) for _ in range(25)]:
   k=np.array(q)@modes
   K=sum(a*M for a,M in zip(k,conductance))
   t=solve(K,b,assume_a='pos')
   J=w@t; C=b@t
   slack=min(J-r['j_lo'],r['j_hi']-J,C-r['c_lo'],r['c_hi']-C)
   min_slack=min(min_slack,slack)
   assert slack>=-2e-12,(i,q,J,C,r,slack)
   checks+=1
 assert abs(vols-root_volume)<=1e-12
 for a,b0 in __import__('itertools').combinations(leaves,2):
  # No positive-measure overlap in the active dimensions.
  overlap=np.array([min(a['x1'],b0['x1'])-max(a['x0'],b0['x0']),min(a['y1'],b0['y1'])-max(a['y0'],b0['y0'])])
  assert not np.all(overlap[active]>0)
print('cases',len(rows),'leaves',sum(map(len,rows.values())),'dense solves',checks,'split cases',split_cases,'budget cases',budget_cases,'min slack',min_slack,'max leaf width',max_width)
