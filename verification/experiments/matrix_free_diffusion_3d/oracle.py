"""Independent affine tetrahedral stiffness, loads and triangular Robin matrix."""
import csv,sys,pathlib,collections
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve
d=pathlib.Path(sys.argv[1])
def group(file):
 out=collections.defaultdict(list)
 for r in csv.DictReader(open(d/file)):out[r['id']].append(r)
 return out
def fl(rows,keys):return np.array([[float(r[k]) for k in keys] for r in rows])
def it(rows,keys):return np.array([[int(r[k]) for k in keys] for r in rows])
ns=group('nodes.csv');cs=group('cells.csv');fs=group('faces.csv');ss=group('summary.csv')
out=[]
for id,nrows in ns.items():
 n,mode=map(int,id.split('_'));x=fl(nrows,'xyz');csr,mf=fl(nrows,['csr','mf']).T
 fixed=it(nrows,['fixed']).ravel().astype(bool);free=~fixed
 values=fl(nrows,['value']).ravel()
 cr=cs[id];t=it(cr,'abcd');k,q=fl(cr,['k','q']).T
 N=len(x);p=x[t];vol=abs(np.linalg.det(p[:,1:]-p[:,:1]))/6
 grad=np.linalg.inv(np.concatenate([np.ones((len(t),4,1)),p],axis=2))[:,1:,:].transpose(0,2,1)
 Ke=vol[:,None,None]*k[:,None,None]*np.einsum('tik,tjk->tij',grad,grad)
 row=np.repeat(t,4,axis=1).ravel();col=np.tile(t,(1,4)).ravel()
 A=coo_matrix((Ke.ravel(),(row,col)),shape=(N,N)).tocsr()
 b=np.bincount(t.ravel(),np.repeat(vol*q/4,4),N)
 fr=fs.get(id,[])
 if fr:
  ri=[];ci=[];vs=[]
  for r in fr:
   idx=np.array([int(r[j]) for j in 'abc']);p=x[idx];area=np.linalg.norm(np.cross(p[1]-p[0],p[2]-p[0]))/2
   coefficient=float(r['coefficient']);ambient=float(r['ambient'])
   if r['kind']=='robin':
    local=coefficient*area/12*(np.ones((3,3))+np.eye(3))
    ri.extend(np.repeat(idx,3));ci.extend(np.tile(idx,3));vs.extend(local.ravel());b[idx]+=coefficient*ambient*area/3
   else:b[idx]-=coefficient*area/3
  A+=coo_matrix((vs,(ri,ci)),shape=(N,N)).tocsr()
 rhs=b[free]-A[free][:,fixed]@values[fixed]
 ref=values.copy();ref[free]=spsolve(A[free][:,free],rhs)
 ef=np.max(abs(ref-mf));ec=np.max(abs(ref-csr));diff=np.max(abs(csr-mf))
 rf=np.linalg.norm((A@mf-b)[free]);rc=np.linalg.norm((A@csr-b)[free])
 assert max(ef,ec,diff)<2e-7,(id,ef,ec,diff)
 assert rf<1e-11*np.linalg.norm(rhs)+1e-10 and rc<1e-11*np.linalg.norm(rhs)+1e-10,(id,rf,rc)
 assert np.array_equal(mf[fixed],values[fixed]) and np.array_equal(csr[fixed],values[fixed])
 cont=300+10*x[:,0]+10*x[:,0]*(1-x[:,0]) if mode==0 else ref
 nodal_rms=np.sqrt(np.mean((mf-cont)**2))
 if mode==0:
  cx=x[t,0].mean(axis=1)
  exact_centroid=300+10*cx+10*cx*(1-cx)
  rms=np.sqrt(np.average((mf[t].mean(axis=1)-exact_centroid)**2,weights=vol))
 else:rms=float('nan')
 out.append(dict(id=id,n=n,mode=mode,max_csr_reference=ec,max_mf_reference=ef,max_difference=diff,csr_true_residual=rc,mf_true_residual=rf,continuum_centroid_rms=rms,nodal_rms=nodal_rms,relative_residual=rf/np.linalg.norm(rhs)))
for mode in [0]:
 rows=[r for r in out if r['mode']==mode]
 assert rows[-1]['continuum_centroid_rms']<rows[0]['continuum_centroid_rms'],rows
with open(d/'oracle.csv','w') as f:
 w=csv.DictWriter(f,fieldnames=list(out[0]));w.writeheader();w.writerows(out)
print('Independent SciPy P1 (12 systems), both native fields, exact fixed values, 24 free residual checks.')
