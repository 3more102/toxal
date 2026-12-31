"""Independent sparse direct solutions and explicit row-scaled no-fill LU reference."""
import csv,sys,pathlib,collections
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve
d=pathlib.Path(sys.argv[1])
def group(f):
 out=collections.defaultdict(list)
 for r in csv.DictReader(open(d/f)):out[r['id']].append(r)
 return out
def col(r,k,c=float):return np.array([c(a[k]) for a in r])
ns=group('nodes.csv');ms=group('matrix.csv');ss=group('summary.csv')
out=[]
for id,nrows in ns.items():
 n,mode=map(int,id.split('_'));N=len(nrows)
 b=col(nrows,'b');exact=col(nrows,'exact');m=ms[id]
 A=coo_matrix((col(m,'value'),(col(m,'row',int),col(m,'col',int))),shape=(N,N)).tocsr()
 # Independently reconstruct upwind diffusion coefficients.
 beta=[.5,4,12][mode];rows=[];cols=[];vals=[]
 def dcoef(i,j,v):return 1 if mode!=2 else 1+(i//4+j//4+(3 if v else 0))%12
 for i in range(n):
  for j in range(n):
   k=i*n+j;w=dcoef(i,max(j-1,0),False);e=dcoef(i,j,False);s=dcoef(max(i-1,0),j,True);nn=dcoef(i,j,True)
   rows.append(k);cols.append(k);vals.append(w+e+s+nn+beta+beta*.3)
   for valid,idx,v in [(j>0,k-1,-w-beta),(j<n-1,k+1,-e),(i>0,k-n,-s-beta*.3),(i<n-1,k+n,-nn)]:
    if valid:rows.append(k);cols.append(idx);vals.append(v)
 R=coo_matrix((vals,(rows,cols)),shape=(N,N)).tocsr()
 assert np.max(abs((A-R).data),initial=0)<1e-13
 ref=spsolve(R,b)
 assert max(abs(ref-exact))<1e-12
 # Dictionary-based ILU(0): independent implementation, update in a fixed
 # sparse pattern rather than using native CSR arrays or merged row loops.
 F=[];sc=[]
 for i in range(N):
  p=R.getrow(i);row=dict(zip(p.indices,p.data));scale=max(abs(v) for v in row.values());sc.append(scale);F.append({j:float(v/scale) for j,v in row.items()})
 for i in range(N):
  for j in sorted(k for k in F[i] if k<i):
   f=F[i][j]/F[j][j];F[i][j]=f
   for k in F[i]:
    if k>j and k in F[j]:F[i][k]-=f*F[j][k]
  assert abs(F[i][i])>=1e-6
 rhs=np.cos(np.arange(N)*.07)/np.array(sc);y=np.empty(N)
 for i in range(N):y[i]=rhs[i]-sum(v*y[j] for j,v in F[i].items() if j<i)
 z=np.empty(N)
 for i in range(N-1,-1,-1):z[i]=(y[i]-sum(v*z[j] for j,v in F[i].items() if j>i))/F[i][i]
 action_error=max(abs(z-col(nrows,'ilu_action')));assert action_error<1e-12
 minpivot=min(abs(F[i][i]) for i in range(N));maxmult=max((abs(v) for i,r in enumerate(F) for j,v in r.items() if j<i),default=0)
 for k,r in enumerate(ss[id]):
  solver=r['solver'];pre=r['preconditioner'];key=('gm_' if solver=='gmres' else 'bi_')+('ilu' if pre=='ilu0' else 'jacobi')
  u=col(nrows,key);err=max(abs(u-ref));res=np.linalg.norm(b-R@u)
  reported=float(r['residual']);threshold=max(1e-13,1e-10*np.linalg.norm(b))
  assert abs(res-reported)<1e-11*(1+np.linalg.norm(b)),(id,key,res,reported)
  if r['converged']=='1':assert res<=threshold+1e-12 and err<1e-6,(id,key,err,res)
  if pre=='ilu0':
   assert int(r['factor_nnz'])==R.nnz and int(r['pivots'])==0
   assert abs(float(r['minpivot'])-minpivot)<1e-12 and abs(float(r['maxmult'])-maxmult)<1e-12
  out.append(dict(id=id,n=n,mode=mode,solver=solver,preconditioner=pre,converged=r['converged'],iterations=r['iterations'],max_field_error=err,true_residual=res,relative_residual=res/np.linalg.norm(b),ilu_action_error=action_error,independent_minpivot=minpivot,independent_maxmult=maxmult))
guards=[]
for r in csv.DictReader(open(d/'guards.csv')):
 A=np.array([[float(r['a00']),1],[1,2]]);b=A@np.array([2.,3.]);x=np.array([float(r['x0']),float(r['x1'])]);res=np.linalg.norm(b-A@x)
 assert abs(float(r['residual'])-res)<1e-10
 if r['converged']=='1':assert max(abs(x-[2,3]))<1e-7 and res<1e-9*np.linalg.norm(b)+1e-12
 assert int(r['modified'])==1 and abs(float(r['minpivot'])-1e-6)<1e-15
 guards.append(dict(id=r['id'],method=r['method'],converged=r['converged'],true_residual=res,max_error=max(abs(x-[2,3]))))
for f,rows in [('oracle.csv',out),('guard_oracle.csv',guards)]:
 with open(d/f,'w') as o:
  w=csv.DictWriter(o,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
print(f'{len(out)} independent field/true residual checks; {len(ns)} independent ILU actions and factor diagnostics; {len(guards)} guarded checks')
