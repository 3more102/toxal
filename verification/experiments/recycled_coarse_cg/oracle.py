import csv,pathlib,sys,collections
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve
from scipy.linalg import solve,eigh,solve_triangular
p=pathlib.Path(sys.argv[1])
def read(n,*keys):
 d=collections.defaultdict(list)
 for r in csv.DictReader(open(p/n)):d[tuple(int(r[k]) for k in keys)].append(r)
 return d
def v(r,k):return float(r[k])
def arr(r,k):return np.array([v(x,k) for x in r])
M=read('matrix.csv','id');Z=read('basis.csv','id','basis');aug=read('augment.csv','id');ss=read('summary.csv','id');so=read('solutions.csv','id','rhs','method');iv=read('inverse.csv','id','probe')
out=[];inv=[];spd=[]
for (id,),rows in M.items():
 s=ss[id,];N=int(s[0]['n']);family=int(s[0]['family']);base=int(s[0]['base'])
 A=coo_matrix((arr(rows,'v'),(arr(rows,'i').astype(int),arr(rows,'j').astype(int))),shape=(N,N)).tocsr()
 assert (A-A.T).nnz==0
 zcols=[arr(Z[k],'v') for k in sorted(Z) if k[0]==id]
 Zraw=np.column_stack(zcols);U=np.linalg.qr(Zraw)[0]
 E=U.T@(A@U);AZ=A@U
 assert np.min(np.linalg.eigvalsh(E))>0
 diag=A.diagonal()
 L=None
 if base==2:
  L=np.zeros((N,N))
  for i in range(N):
   for j in sorted(A.indices[A.indptr[i]:A.indptr[i+1]]):
    if j>=i:break
    L[i,j]=(A[i,j]-L[i,:j]@L[j,:j])/L[j,j]
   L[i,i]=np.sqrt(A[i,i]-L[i,:i]@L[i,:i])
 def action(r):
  c=solve(E,U.T@r,assume_a='pos');q=U@c;proj=r-AZ@c
  z=proj/diag if base==1 else solve_triangular(L.T,solve_triangular(L,proj,lower=True),lower=False) if base==2 else proj
  return q+z-U@solve(E,AZ.T@z,assume_a='pos')
 # Independently recover all input basis candidates; these fixtures
 # are intentionally linearly independent.
 a=aug[id,][0];assert int(a['dimension'])==len(zcols)==int(a['accepted'])
 cols=[]
 for key,pr in sorted(iv.items()):
  if key[0]!=id:continue
  b=arr(pr,'b');z=arr(pr,'z');ref=action(b)
  err=np.max(abs(z-ref));rel=err/max(1.,np.max(abs(ref)))
  assert rel<2e-9,(id,key,rel)
  count=N if N==64 else 3
  if key[1]<count and N==64:cols.append(z)
  ext=0.
  if key[1]>=count:
   # Exact coarse action M^-1 A z = z, subject to finite arithmetic.
   ext=np.max(abs(z-zcols[key[1]-count]))/max(1.,np.max(abs(zcols[key[1]-count])))
   assert ext<2e-9,(id,key,ext)
  inv.append([id,key[1],err,rel,ext])
 if cols:
  B=np.column_stack(cols)
  sym=np.max(abs(B-B.T));minv=np.linalg.eigvalsh((B+B.T)/2)[0]
  assert sym/max(1,np.max(abs(B)))<1e-10 and minv>0.
  spd.append([id,N,sym,minv])
 for r in s:
  j=int(r['rhs']);method=int(r['method']);p0=so[id,j,method];b=arr(p0,'b');x=arr(p0,'x')
  ref=spsolve(A,b)
  rr=np.linalg.norm(b-A@x);xerr=np.linalg.norm(x-ref)/max(1.,np.linalg.norm(ref))
  # Absolute mismatch may be somewhat larger with independent sparse
  # summation; compare against the norm at native original tolerance.
  assert abs(rr-v(r,'residual'))<=2e-10*max(1.,np.linalg.norm(b))
  if int(r['validated']):
   assert rr<=v(r,'limit')*1.01+1e-10 and xerr<1e-6,(id,j,method,rr,v(r,'limit'),xerr)
  out.append([id,family,N,j,method,int(r['converged']),int(r['validated']),int(r['iterations']),rr,v(r,'limit'),xerr,abs(rr-v(r,'residual'))])
for nm,hd,rows in [('oracle-solves.csv',['id','family','n','rhs','method','converged','validated','iterations','original_residual','limit','relative_solution_error','residual_difference'],out),('oracle-inverse.csv',['id','probe','max_action_error','relative_action_error','relative_coarse_exact_error'],inv),('oracle-spd.csv',['id','n','symmetry_error','min_eigenvalue'],spd)]:
 with open(p/nm,'w',newline='') as f:w=csv.writer(f);w.writerow(hd);w.writerows(rows)
print(f'{len(out)} independently solved original systems, {len(inv)} inverse actions, {len(spd)} full inverse SPD references')
