"""Independent SciPy direct solve, SPD/IC factor and thermal continuum oracle."""
import csv,sys,pathlib,collections
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve,eigsh
from scipy.linalg import eigvalsh
d=pathlib.Path(sys.argv[1])
def group(name):
 out=collections.defaultdict(list)
 for r in csv.DictReader(open(d/name)):out[r['id']].append(r)
 return out
s=group('summary.csv');v=group('values.csv');mat=group('matrices.csv');tet=group('tetrahedra.csv')
out=[];cache={}
for key,ss in s.items():
 r=ss[0];fam=int(r['family']);mode=int(r['mode']);N=int(r['dofs']);contrast=float(r['contrast']);n=int(r['n'])
 if not int(r['converged']):continue
 vals=v[key];u=np.array([float(a['value']) for a in vals]);assert len(u)==N
 if fam==0:
  ts=mat[key];A=coo_matrix((np.array([float(a['value']) for a in ts]),(np.array([int(a['i']) for a in ts]),np.array([int(a['j']) for a in ts]))),shape=(N,N)).tocsr()
  b=np.array([float(a['rhs']) for a in vals]);free=np.ones(N,dtype=bool)
  exact=(.25+np.sin(.17*np.arange(N)))/contrast**((np.arange(N)%4)/3)
  ref=spsolve(A,b);analytic=float(np.max(abs(u-exact)));energy_error=0.
 else:
  x=np.array([[float(a[k]) for k in 'xyz'] for a in vals]);t=np.array([[int(a[k]) for k in 'abcd'] for a in tet[key]])
  q=x[t];vol=abs(np.linalg.det(q[:,1:]-q[:,:1]))/6
  grad=np.linalg.inv(np.concatenate([np.ones((len(t),4,1)),q],axis=2))[:,1:,:]
  axis=np.array([1.,-1.,2.])/np.sqrt(6);K=np.eye(3)+(contrast-1)*np.outer(axis,axis)
  local=vol[:,None,None]*np.einsum('tki,kl,tlj->tij',grad,K,grad)
  A=coo_matrix((local.ravel(),(np.repeat(t,4,axis=1).ravel(),np.tile(t,(1,4)).ravel())),shape=(N,N)).tocsr()
  b=np.bincount(t.ravel(),np.repeat(vol*2*(contrast+2)/4,4),N)
  fixed=np.any((x==0)|(x==1),axis=1);free=~fixed
  exact=(x*(1-x)).sum(axis=1);ref=exact.copy()
  ref[free]=spsolve(A[free][:,free],b[free]-A[free][:,fixed]@ref[fixed]);analytic=float(np.sqrt(np.mean((u-exact)**2)))
  # Exact tetrahedral moment integration of (grad u_exact-grad u_h)^T K (...)
  gu=np.einsum('tki,ti->tk',grad,u[t]);a=1-gu
  sums=q.sum(axis=1);mean=sums/4
  second=(np.einsum('ti,tj->tij',sums,sums)+np.einsum('tvi,tvj->tij',q,q))/20
  energy_error=float(np.sqrt(np.sum(vol*(np.einsum('ti,ij,tj->t',a,K,a)-4*np.einsum('ti,ij,tj->t',a,K,mean)+4*np.einsum('ij,tij->t',K,second)))))
 err=float(np.max(abs(u-ref)));res=float(np.linalg.norm((A@u-b)[free]))
 assert err<2e-7,(key,err)
 M=A[free][:,free].toarray();D=np.sqrt(np.diag(M));M=M/D[:,None]/D[None,:]
 ck=(fam,n,contrast)
 if ck not in cache:
  ev=eigvalsh(M);assert ev[0]>0
  cache[ck]=[ev[0],ev[-1]/ev[0]]
 shift=float(r['shift'])
 # Independently verify the selected shifted factor is a positive triangular
 # zero-fill normalized factor; no fallback masking invalid A.
 if mode==2:
  L=np.zeros_like(M)
  for i in range(len(M)):
   for j in np.flatnonzero(M[i,:i]):
    L[i,j]=(M[i,j]-np.dot(L[i,:j],L[j,:j]))/L[j,j]
   piv=1+shift-np.dot(L[i,:i],L[i,:i]);assert piv>0,(key,piv);L[i,i]=np.sqrt(piv)
 out.append(dict(id=key,family=fam,n=n,contrast=contrast,mode=mode,max_direct_error=err,free_residual=res,analytic_error=analytic,analytic_energy_error=energy_error,equilibrated_lambda_min=cache[ck][0],equilibrated_condition=cache[ck][1],shift=shift))
with (d/'oracle.csv').open('w') as f:
 w=csv.DictWriter(f,fieldnames=list(out[0]));w.writeheader();w.writerows(out)
print('Independent SPD/direct numerical oracle',len(out),'accepted cases; max field diff',max(r['max_direct_error'] for r in out))
