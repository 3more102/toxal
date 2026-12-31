"""Independent SciPy sparse direct, analytic Laplacian eigenpair and SPD action."""
import csv,sys,pathlib,collections
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve
from scipy.linalg import eigvalsh
p=pathlib.Path(sys.argv[1])
def groups(file):
 out=collections.defaultdict(list)
 for r in csv.DictReader(open(p/file)):out[r['id']].append(r)
 return out
def col(rows,k,cast=float):return np.array([cast(r[k]) for r in rows])
nodes=groups('nodes.csv');edges=groups('matrix.csv');summary=groups('summary.csv');levels=groups('levels.csv')
out=[]
for id,nr in nodes.items():
 n,mode=map(int,id.split('_'));N=len(nr);x=col(nr,'x');y=col(nr,'y');b=col(nr,'b');exact=col(nr,'exact')
 er=edges[id];A=coo_matrix((col(er,'value'),(col(er,'row',int),col(er,'col',int))),shape=(N,N)).tocsr()
 assert (A-A.T).nnz==0;assert np.min(A@np.ones(N))>=0
 # Reconstruct exact discrete operator independently from coordinates,
 # not just trusting exported native matrix.
 h=1/(n+1);i=np.rint(y/h-1).astype(int);j=np.rint(x/h-1).astype(int)
 grid={ (a,b):k for k,(a,b) in enumerate(zip(i,j))};row=[];cc=[];vv=[]
 for k,(a,b0) in enumerate(zip(i,j)):
  diag=(a==0)+(a==n-1)+(b0==0)+(b0==n-1) # bool in numpy OR issue avoided below
  diag=sum(int(v) for v in (a==0,a==n-1,b0==0,b0==n-1))
  for aa,bb in [(a-1,b0),(a+1,b0),(a,b0-1),(a,b0+1)]:
   if (aa,bb) not in grid:continue
   # conductance symmetric at lower-coordinate endpoint.
   w=1 if mode==0 else 1+((min(a,aa)//4+min(b0,bb)//4+(3 if a!=aa else 0))%8)
   row.append(k);cc.append(grid[aa,bb]);vv.append(-w);diag+=w
  row.append(k);cc.append(k);vv.append(diag)
 refA=coo_matrix((vv,(row,cc)),shape=(N,N)).tocsr()
 assert (A-refA).nnz==0,(id,'matrix mismatch')
 ref=spsolve(refA,b)
 # The uniform manufactured RHS is an exact eigenvector of the discrete
 # five-point Laplacian: discrete solution is scaled by analytic eigenvalue.
 if mode==0:
  analytic=2*np.pi**2*h*h/(8*np.sin(np.pi*h/2)**2)*exact
 else:analytic=exact
 assert np.max(np.abs(ref-analytic))<5e-12,(id,np.max(abs(ref-analytic)))
 errs=[];resids=[];rows=summary[id]
 for m in ['cg','ic0','amg']:
  u=col(nr,'none' if m=='cg' else m);err=max(abs(u-ref));res=np.linalg.norm(b-A@u)
  claim=next(r for r in rows if r['method']==m)
  assert err<2e-7 and claim['converged']=='1',(id,m,err,res)
  assert res<1e-10*np.linalg.norm(b)+1e-12,(id,m,res)
  assert abs(res-float(claim['residual']))<1e-11*(1+np.linalg.norm(b)),(id,m,res,claim['residual'])
  errs.append(err);resids.append(res)
 lr=levels[id];sizes=col(lr,'n',int);nz=col(lr,'nnz',int)
 assert sizes[0]==N and np.all(sizes[1:]<sizes[:-1]);assert sizes[-1]<=16 or len(sizes)==32
 out.append(dict(id=id,n=n,mode=mode,analytic_discrete_error=np.max(abs(ref-analytic)),max_cg_error=errs[0],max_ic0_error=errs[1],max_amg_error=errs[2],max_cg_residual=resids[0],max_ic0_residual=resids[1],max_amg_residual=resids[2],continuum_rms=np.sqrt(np.mean((col(nr,'amg')-exact)**2)),levels=len(sizes),operator_complexity=nz.sum()/nz[0]))
B=np.zeros((25,25))
for r in csv.DictReader(open(p/'inverse.csv')):B[int(r['i']),int(r['j'])]=float(r['value'])
sym=np.max(abs(B-B.T));ev=eigvalsh(B)
assert sym<1e-13 and ev[0]>0,(sym,ev)
# Independent spectrum/linear action of the fixed V-cycle.
with open(p/'spd.csv','w') as f:
 f.write('size,max_asymmetry,min_eigenvalue,max_eigenvalue,condition\n')
 f.write(f'25,{sym:.17g},{ev[0]:.17g},{ev[-1]:.17g},{ev[-1]/ev[0]:.17g}\n')
rr=[r for r in out if r['mode']==0]
assert all(rr[i]['continuum_rms']>rr[i+1]['continuum_rms'] for i in range(len(rr)-1))
with open(p/'oracle.csv','w') as f:
 w=csv.DictWriter(f,fieldnames=list(out[0]));w.writeheader();w.writerows(out)
print('8 independent sparse systems, 24 field/residual comparisons; 25x25 symmetric positive inverse spectrum')
