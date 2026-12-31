import csv,sys,math
from pathlib import Path
from collections import defaultdict
from fractions import Fraction
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve
from scipy.linalg import eigh,solve_banded
p=Path(sys.argv[1])
def tab(name):
 return [{k:float(v) for k,v in x.items()} for x in csv.DictReader((p/(name+'.csv')).open())]
edges=defaultdict(list);rhs=defaultdict(list);matrix=defaultdict(list)
for name,group in [('edges',edges),('rhs',rhs),('matrix',matrix)]:
 for r in tab(name):group[int(r['n']),int(r['case'])].append(r)
sol=defaultdict(list);inv=defaultdict(list)
for name,g,k in [('solutions',sol,'x'),('inverse',inv,'z')]:
 for r in tab(name):g[int(r['n']),int(r['case']),int(r['method'])].append(r[k])
refs={};As={};Bs={};cond={};max_diag_ulp=0;max_inv=0
for key,rs in edges.items():
 n,c=key;u=np.array([r['u'] for r in rs]);v=np.array([r['v'] for r in rs]);g=np.array([r['g'] for r in rhs[key]])
 b=np.array([[r['u'],r['v']] for r in rhs[key]]).ravel()
 es=matrix[key];A=coo_matrix(([r['a'] for r in es],([int(r['i']) for r in es],[int(r['j']) for r in es])),shape=(2*n,2*n)).tocsr()
 D=A.toarray();assert np.array_equal(D,D.T)
 for i in range(n):
  for j,e in enumerate((u,v)):
   exact=Fraction(float(e[i]))+Fraction(float(e[i+1]))+Fraction(float(g[i]))
   d=D[2*i+j,2*i+j];ulp=abs(float(Fraction(float(d))-exact))/math.ulp(d)
   max_diag_ulp=max(max_diag_ulp,ulp);assert ulp<=1.01
   assert D[2*i+j,2*i+1-j]==-g[i]
   if i+1<n:assert D[2*i+j,2*i+j+2]==-e[i+1]
 row_margin=np.diag(D)-(np.abs(D).sum(axis=1)-np.diag(D));assert np.min(row_margin)>-1e-7
 assert np.min(row_margin[[0,1,-2,-1]])>0
 x=spsolve(A,b);refs[key]=x;As[key]=A;Bs[key]=b
 def block(e,r):
  return np.diag(e[:-1]+e[1:]+r)+np.diag(-e[1:-1],1)+np.diag(-e[1:-1],-1)
 def tridiag(e,r,b):
  ab=np.zeros((3,n));ab[1]=e[:-1]+e[1:]+r;ab[0,1:]=-e[1:-1];ab[2,:-1]=-e[1:-1]
  return solve_banded((1,1),ab,b)
 e=(u+v)/2
 for method in (2,3):
  P=np.zeros_like(D)
  if method==2:
   a1=tridiag(u,g,b[::2]);a2=tridiag(v,g,b[1::2]);z=np.column_stack([a1,a2]).ravel()
   P[::2,::2]=block(u,g);P[1::2,1::2]=block(v,g)
  else:
   a1=tridiag(e,0*g,b[::2]+b[1::2]);a2=tridiag(e,2*g,b[::2]-b[1::2]);z=np.column_stack([(a1+a2)/2,(a1-a2)/2]).ravel()
   P[::2,::2]=P[1::2,1::2]=(block(e,0*g)+block(e,2*g))/2
   P[1::2,::2]=P[::2,1::2]=(block(e,0*g)-block(e,2*g))/2
  rel=np.linalg.norm(np.array(inv[*key,method])-z)/max(np.linalg.norm(z),1e-300)
  max_inv=max(max_inv,rel);assert rel<1e-7,(key,method,rel)
  eig=eigh(D,P,eigvals_only=True);assert eig[0]>0
  cond[*key,method]=eig[-1]/eig[0]
 eig=eigh(D,np.diag(np.diag(D)),eigvals_only=True);cond[*key,0]=eig[-1]/eig[0]
 eig=eigh(D,eigvals_only=True);cond[*key,1]=eig[-1]/eig[0] # original condition, not IC0 condition
rows=[];max_res=0;max_rel=0;passes=defaultdict(int);fail=defaultdict(int)
for r in tab('summary'):
 key=int(r['n']),int(r['case']);m=int(r['method']);A=As[key];b=Bs[key];x=np.array(sol[*key,m])
 # Exported matrix and native CSR use different binary64 reduction order.
 res=np.linalg.norm(b-A@x);d=abs(res-r['original_residual'])
 max_res=max(max_res,d)
 target=max(1e-12,1e-7*r['initial_residual'])
 # Conservative sparse multiplication roundoff allowance; only used to
 # compare externally recomputed residual, never to promote a native failure.
 roundoff=16*np.finfo(float).eps*np.linalg.norm(abs(A)@abs(x))
 assert d<=roundoff+1e-12,(key,m,d,roundoff)
 rel=np.linalg.norm(x-refs[key])/np.linalg.norm(refs[key])
 if r['converged']:
  assert res<=target+roundoff+1e-12,(key,m,res,target,roundoff)
  max_rel=max(max_rel,rel);passes[m]+=1
 else:fail[m]+=1
 rows.append([*key,m,r['converged'],r['iterations'],res,target,roundoff,rel,cond[*key,m]])
with (p/'independent.csv').open('w') as f:
 w=csv.writer(f);w.writerow(['n','case','method','converged','iterations','independent_residual','target','roundoff_allowance','relative_solution_error','condition_jacobi_or_original_for_ic0_or_block']);w.writerows(rows)
print('passes',dict(passes),'failures',dict(fail),'max assembly diagonal ulp',max_diag_ulp,'max block inverse relative error',max_inv,'max independent residual difference',max_res,'max qualified relative solution error',max_rel)
