"""Independent affine tetra thermal matrix/RHS, sparse direct solution and conditioning."""
import csv,sys
from pathlib import Path
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import eigsh,spsolve

def group(path,keys):
 out={}
 for r in csv.DictReader(open(path)):out.setdefault(tuple(r[k] for k in keys),[]).append(r)
 return out

p=Path(sys.argv[1]);out=Path(sys.argv[2])
nodes=group(p/"nodes.csv",["case","n"]);cells=group(p/"cells.csv",["case","n"])
faces=group(p/"faces.csv",["case","n"]);summary=group(p/"summary.csv",["case","n"])
result=[]
for key,nr in nodes.items():
 case,n=key;sm=summary[key][0];cr=cells[key]
 pts=np.array([[float(r[v]) for v in ("x","y","z")] for r in nr])
 u=np.array([float(r["T"]) for r in nr]);raw=np.array([float(r["raw_solver_value"]) for r in nr])
 exact=np.array([float(r["analytic_T"]) for r in nr])
 pins=np.array([float(r["prescribed"]) for r in nr])
 connect=np.array([[int(r[f"n{i}"]) for i in range(4)] for r in cr])
 tet=pts[connect]
 mat=np.concatenate((np.ones((len(tet),4,1)),tet),axis=2)
 volume=abs(np.linalg.det(mat))/6
 g=np.linalg.inv(mat)[:,1:,:].transpose(0,2,1)
 D=np.diag([float(sm[k]) for k in ("kx","ky","kz")])
 local=volume[:,None,None]*np.einsum("nai,ij,nbj->nab",g,D,g)
 rr=np.repeat(connect,4,axis=1).ravel();cc=np.tile(connect,(1,4)).ravel();vv=local.ravel()
 rhs=np.zeros(len(pts));weights=np.zeros(len(pts))
 np.add.at(rhs,connect.ravel(),np.repeat(volume*float(sm["Q"])/4,4))
 np.add.at(weights,connect.ravel(),np.repeat(volume/4,4))
 for face in faces.get(key,[]):
  i=np.array([int(face[f"n{k}"]) for k in range(3)]);a,b,c=pts[i];area=np.linalg.norm(np.cross(b-a,c-a))/2
  if face["bc"]=="Robin":
   h=float(face["value1"]);ambient=float(face["value2"])
   local_robin=area*h*(np.eye(3)+np.ones((3,3)))/12
   rr=np.r_[rr,np.repeat(i,3)];cc=np.r_[cc,np.tile(i,3)];vv=np.r_[vv,local_robin.ravel()]
   rhs[i]+=area*h*ambient/3
  else:rhs[i]-=area*float(face["value1"])/3
 K=coo_matrix((vv,(rr,cc)),shape=(len(pts),len(pts))).tocsr()
 if case=="floating_neumann":pins[0]=0.;assert abs(raw[0])<1e-14
 ids=np.flatnonzero(~np.isfinite(pins));fixed=np.flatnonzero(np.isfinite(pins))
 assert np.array_equal(raw[fixed],pins[fixed])
 ref=np.zeros(len(pts));ref[fixed]=pins[fixed]
 if len(ids):
  A=K[ids,:][:,ids].tocsr();b=rhs[ids]-K[ids,:][:,fixed]@pins[fixed]
  ref[ids]=spsolve(A,b)
  native_res=float(np.linalg.norm(A@raw[ids]-b))
  v0=np.sin(np.arange(len(ids))+.123)+.2
  if len(ids)>1:
   lmax=float(eigsh(A,1,which="LA",return_eigenvectors=False,v0=v0)[0])
   lmin=float(eigsh(A,1,sigma=0,which="LM",return_eigenvectors=False,v0=v0)[0])
  else:lmin=lmax=float(A[0,0])
  cond=lmax/lmin;full_cond=max(lmax,1.)/min(lmin,1.)
 else:native_res=0.;cond=float("nan");full_cond=1.
 raw_error=float(np.max(abs(raw-ref)))
 if case=="floating_neumann":ref-=np.dot(weights,ref)/weights.sum();assert abs(np.dot(weights,u)/weights.sum())<1e-12
 physics_error=float(np.max(abs(u-ref)))
 residual_diff=abs(native_res-float(sm["residual"]))
 analytic_error=float(np.max(abs(exact-u)))
 assert physics_error<2e-6 and raw_error<2e-6 and analytic_error<2e-6
 assert residual_diff<1e-9
 assert abs(volume.sum()-.04*.02*.004)<1e-13
 assert int(sm["source_callback_count"])==len(tet)*4
 result.append([case,n,len(ids),physics_error,raw_error,analytic_error,native_res,residual_diff,cond,full_cond])
 print(case,n,len(ids),"physical sparse error",physics_error,"residual diff",residual_diff,"condition reduced/full",cond,full_cond)
with open(out,"w",newline="") as f:
 w=csv.writer(f);w.writerow(["case","n","free_dofs","physical_sparse_abs_err_K","gauged_sparse_abs_err_K","analytic_nodal_abs_err_K","independent_residual_norm","residual_norm_diff","reduced_spectral_condition","full_identity_spectral_condition"]);w.writerows(result)
print("validated",len(result),"native thermal configurations")
