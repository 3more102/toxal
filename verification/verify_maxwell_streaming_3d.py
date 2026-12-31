"""Independent affine tetrahedron/Nedelec analytic matrices and complex sparse solve."""
import csv,itertools,sys
from pathlib import Path
import numpy as np
from scipy.sparse import coo_matrix,bmat
from scipy.sparse.linalg import spsolve

def groups(path,keys):
 out={}
 for r in csv.DictReader(open(path)):out.setdefault(tuple(r[k] for k in keys),[]).append(r)
 return out

p=Path(sys.argv[1]);out=Path(sys.argv[2])
nodes=groups(p/"nodes.csv",["n"]);cells=groups(p/"cells.csv",["case","n"])
edges=groups(p/"edges.csv",["case","n"]);matrix=groups(p/"matrix.csv",["case","n","kind"])
solutions=groups(p/"solutions.csv",["case","n"])
result=[]
for (case,n),cr in cells.items():
 xyz=np.array([[float(r[k]) for k in ("x","y","z")] for r in nodes[(n,)]])
 tet=np.array([[int(r[f"n{i}"]) for i in range(4)] for r in cr])
 all_edges=sorted(set(tuple(sorted(t[i] for i in pair)) for t in tet for pair in itertools.combinations(range(4),2)))
 count_faces={}
 for t in tet:
  for face in itertools.combinations(t,3):
   f=tuple(sorted(face));count_faces[f]=count_faces.get(f,0)+1
 bc_faces=[f for f,x in count_faces.items() if x==1 and
           (case in ("full_pec_lossy","cavity") or (case=="selective_lossy" and np.all(xyz[list(f),0]==0)))]
 bc_edges=set(tuple(sorted(pair)) for f in bc_faces for pair in itertools.combinations(f,2))
 free=[e for e in all_edges if e not in bc_edges]
 emap={e:i for i,e in enumerate(all_edges)};fmap={e:i for i,e in enumerate(free)}
 er=edges[case,n];assert all_edges==[(int(r["n0"]),int(r["n1"])) for r in er]
 assert [fmap.get(e,-1) for e in all_edges]==[int(r["reduced"]) for r in er]
 row=[];col=[];stiff=[];mass=[];load=np.zeros(len(all_edges),complex)
 for t,r in zip(tet,cr):
  pts=xyz[t];affine=np.column_stack((np.ones(4),pts))
  inv=np.linalg.inv(affine);g=inv[1:,:].T;vol=abs(np.linalg.det(affine))/6
  basis=[];curl=[];ledges=[]
  for i,j in itertools.combinations(range(4),2):
   sign=1 if t[i]<t[j] else -1
   nb=np.zeros((4,3));nb[i]=sign*g[j];nb[j]=-sign*g[i]
   basis.append(nb);curl.append(2*sign*np.cross(g[i],g[j]));ledges.append(tuple(sorted((t[i],t[j]))))
  basis=np.array(basis);curl=np.array(curl)
  mm=vol/20*(np.einsum("eij,fij->ef",basis,basis)+basis.sum(1)@basis.sum(1).T)
  kk=vol*(curl@curl.T)
  eps=complex(float(r["eps_re"]),float(r["eps_im"]));mu=float(r["mu_re"])
  force=np.array([complex(float(r[f"F{j}_re"]),float(r[f"F{j}_im"])) for j in ("x","y","z")])
  for i,e in enumerate(ledges):
   load[emap[e]]+=vol*np.dot(basis[i].mean(0),force)
   if e not in fmap:continue
   for j,f in enumerate(ledges):
    if f not in fmap:continue
    row.append(fmap[e]);col.append(fmap[f]);stiff.append(kk[i,j]/mu);mass.append(mm[i,j]*eps)
 N=len(free)
 K=coo_matrix((stiff,(row,col)),shape=(N,N)).tocsr()
 M=coo_matrix((mass,(row,col)),shape=(N,N)).tocsr()
 def native(kind,dim):
  a=matrix[case,n,kind]
  return coo_matrix(([float(r["value"]) for r in a],([int(r["row"]) for r in a],[int(r["column"]) for r in a])),shape=(dim,dim)).tocsr()
 def max_abs(A):return float(np.max(abs(A.data))) if A.nnz else 0.
 if case=="cavity":
  dk=max_abs(native("K",N)-K);dm=max_abs(native("M",N)-M.real)
  result.append([case,n,N,dk,dm,0.,0.,0.])
  assert max(dk,dm)<1e-10
 else:
  A=K-2.3**2*M
  realblock=bmat([[A.real,-A.imag],[A.imag,A.real]],format="csr")
  err=max_abs(native("A",2*N)-realblock)
  sr=solutions[case,n]
  load_native=np.array([complex(float(r["load_re"]),float(r["load_im"])) for r in sr])
  v_native=np.array([complex(float(r["field_re"]),float(r["field_im"])) for r in sr])
  lerr=float(np.max(abs(load-load_native)))
  idx=[emap[e] for e in free]
  v_ref=spsolve(A,load[idx])
  serr=float(np.max(abs(v_ref-v_native[idx])))
  rel=float(np.linalg.norm(A@v_native[idx]-load[idx])/np.linalg.norm(load[idx]))
  assert np.max(abs(v_native[[emap[e] for e in bc_edges]]),initial=0)==0
  assert err<1e-10 and lerr<1e-12 and serr<1e-8 and rel<2e-9
  result.append([case,n,N,err,0.,lerr,serr,rel])
 print(case,n,"free edges",N,"errors",result[-1][3:],flush=True)
with open(out,"w",newline="") as f:
 writer=csv.writer(f);writer.writerow(["case","n","free_edges","matrix_max_abs_error","cavity_mass_max_abs_error","load_max_abs_error","solution_max_abs_error","relative_residual"]);writer.writerows(result)
print("validated",len(result),"independent sparse cases")
