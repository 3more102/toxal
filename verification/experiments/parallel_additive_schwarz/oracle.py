"""Independent grid matrix, SciPy direct solution, graph overlap and dense local inverse."""
import csv,sys,pathlib,collections
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve
from scipy.linalg import eigvalsh
d=pathlib.Path(sys.argv[1])
def group(f):
 out=collections.defaultdict(list)
 for r in csv.DictReader(open(d/f)):out[r['id']].append(r)
 return out
def col(r,k,c=float):return np.array([c(a[k]) for a in r])
ns=group('nodes.csv');ms=group('matrix.csv');ss=group('summary.csv');bs=group('blocks.csv')
out=[]
def expansions(A,labels,hops):
 blocks=[]
 for label in range(max(labels)+1):
  core=set(np.flatnonzero(labels==label));ext=set(core)
  for _ in range(hops):
   nxt=set(ext)
   for i in ext:nxt.update(A.indices[A.indptr[i]:A.indptr[i+1]])
   ext=nxt
  blocks.append((len(core),sorted(ext)))
 return blocks
for id,nrows in ns.items():
 n,mode=map(int,id.split('_'));N=len(nrows);x=col(nrows,'x');y=col(nrows,'y');b=col(nrows,'b');exact=col(nrows,'exact');labels=col(nrows,'label',int)
 m=ms[id];A=coo_matrix((col(m,'value'),(col(m,'row',int),col(m,'col',int))),shape=(N,N)).tocsr()
 # Independent graph assembly from grid index and edge functions.
 rows=[];cols=[];vals=[]
 def weight(i,j,vertical):return 1 if mode==0 else 1+(i//4+j//4+(3 if vertical else 0))%8
 for i in range(n):
  for j in range(n):
   k=i*n+j;diag=sum(int(z) for z in (i==0,i==n-1,j==0,j==n-1))
   for aa,bb in [(i-1,j),(i+1,j),(i,j-1),(i,j+1)]:
    if aa<0 or aa>=n or bb<0 or bb>=n:continue
    w=weight(min(i,aa),min(j,bb),i!=aa);rows.append(k);cols.append(aa*n+bb);vals.append(-w);diag+=w
   rows.append(k);cols.append(k);vals.append(diag)
 R=coo_matrix((vals,(rows,cols)),shape=(N,N)).tocsr();assert (A-R).nnz==0
 ref=spsolve(R,b)
 if mode==0:
  h=1/(n+1);m0=np.sin(np.pi*x)*np.sin(np.pi*y);m1=.1*np.sin(3*np.pi*x)*np.sin(2*np.pi*y)
  l0=8*np.sin(np.pi*h/2)**2;l1=4*(np.sin(3*np.pi*h/2)**2+np.sin(2*np.pi*h/2)**2)
  ana=np.pi**2*h*h*(2*m0/l0+13*m1/l1)
 else:ana=exact
 assert max(abs(ref-ana))<1e-12
 for r in ss[id]:
  method=r['method'];u=col(nrows,method);err=max(abs(u-ref));res=np.linalg.norm(b-R@u)
  assert r['converged']=='1' and err<1e-7 and res<=1e-10*np.linalg.norm(b)+1e-12,(id,method,err,res)
  assert abs(res-float(r['residual']))<1e-11*(1+np.linalg.norm(b))
  if method.startswith('s'):
   ov=int(r['overlap']);expanded=expansions(R,labels,ov);br=[z for z in bs[id] if z['method']==method]
   assert len(expanded)==len(br)==int(r['blocks'])
   entries=sum(len(e)*(len(e)+1)//2 for _,e in expanded)
   assert entries==int(r['factor_entries'])
   assert all((core,len(ext))==(int(z['core']),int(z['expanded'])) for (core,ext),z in zip(expanded,br))
   requested=int(method[-1]);assert int(r['workers'])==min(requested,len(expanded))
  out.append(dict(id=id,n=n,mode=mode,method=method,max_sparse_reference_error=err,true_residual=res,relative_residual=res/np.linalg.norm(b),continuum_rms=np.sqrt(np.mean((u-exact)**2))))
 assert np.array_equal(col(nrows,'s1w1'),col(nrows,'s1w4')) and np.array_equal(col(nrows,'s1w1'),col(nrows,'s1w8'))
# Independent exact additive inverse on 6x6 grid with 4 overlapping blocks.
n=6;N=n*n;labels=np.array([(i//3)*2+j//3 for i in range(n) for j in range(n)])
A=np.zeros((N,N))
for i in range(n):
 for j in range(n):
  k=i*n+j;A[k,k]=4
  for aa,bb in [(i-1,j),(i+1,j),(i,j-1),(i,j+1)]:
   if 0<=aa<n and 0<=bb<n:A[k,aa*n+bb]=-1
 R=coo_matrix(A).tocsr()
B=np.zeros_like(A)
for _,e in expansions(R,labels,1):
 idx=np.ix_(e,e);B[idx]+=np.linalg.inv(A[idx])
native=np.zeros_like(B)
for r in csv.DictReader(open(d/'inverse.csv')):
 assert r['one']==r['four'];native[int(r['i']),int(r['j'])]=float(r['one'])
err=max(abs(native-B).ravel());sym=max(abs(native-native.T).ravel());ev=eigvalsh(native)
assert err<1e-13 and sym<1e-13 and ev[0]>0,(err,sym,ev[0])
with open(d/'inverse_oracle.csv','w') as f:
 f.write('dimension,max_reference_error,max_asymmetry,min_eigenvalue,max_eigenvalue\n')
 f.write(f'{N},{err:.17g},{sym:.17g},{ev[0]:.17g},{ev[-1]:.17g}\n')
with open(d/'oracle.csv','w') as f:
 w=csv.DictWriter(f,fieldnames=list(out[0]));w.writeheader();w.writerows(out)
print('42 independent original field/residual checks; all domain membership sizes and factor counts; 36x36 exact additive inverse and SPD spectrum')
