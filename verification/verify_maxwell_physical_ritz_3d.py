"""Independent Nedelec affine moments, SciPy generalized dense reference and mode checks."""
import csv,itertools,sys,math
from pathlib import Path
import numpy as np
from scipy.linalg import eigh
from scipy.sparse import coo_matrix

def group(path,keys):
 out={}
 for r in csv.DictReader(open(path)):out.setdefault(tuple(r[k] for k in keys),[]).append(r)
 return out

p=Path(sys.argv[1]);out=Path(sys.argv[2])
nodes=group(p/"nodes.csv",["fixture"]);cells=group(p/"cells.csv",["fixture"])
edges=group(p/"edges.csv",["fixture"]);matrices=group(p/"matrix.csv",["fixture","kind"])
modes=group(p/"modes.csv",["fixture","shift_scale","subspace_limit","mode"])
status=list(csv.DictReader(open(p/"status.csv")))
refs={}
for (fixture,),cr in cells.items():
 xyz=np.array([[float(r[k]) for k in ["x","y","z"]] for r in nodes[(fixture,)]])
 tet=np.array([[int(r[f"n{i}"]) for i in range(4)] for r in cr])
 all_edges=sorted(set(tuple(sorted((t[i],t[j]))) for t in tet for i,j in itertools.combinations(range(4),2)))
 faces={}
 for t in tet:
  for ff in itertools.combinations(t,3):
   f=tuple(sorted(ff));faces[f]=faces.get(f,0)+1
 boundary_faces=[f for f,count in faces.items() if count==1]
 pec=set(tuple(sorted(e)) for f in boundary_faces for e in itertools.combinations(f,2))
 boundary_nodes={v for f in boundary_faces for v in f}
 free=[e for e in all_edges if e not in pec];fmap={e:j for j,e in enumerate(free)}
 assert all_edges==[(int(r["n0"]),int(r["n1"])) for r in edges[(fixture,)]]
 assert [fmap.get(e,-1) for e in all_edges]==[int(r["reduced"]) for r in edges[(fixture,)]]
 row=[];col=[];mass=[];stiff=[]
 for t,r in zip(tet,cr):
  A=np.column_stack((np.ones(4),xyz[t]));vol=abs(np.linalg.det(A))/6
  g=np.linalg.inv(A)[1:,:].T;nb=[];curl=[];ee=[]
  for i,j in itertools.combinations(range(4),2):
   sign=1 if t[i]<t[j] else -1
   basis=np.zeros((4,3));basis[i]=sign*g[j];basis[j]=-sign*g[i]
   nb.append(basis);curl.append(2*sign*np.cross(g[i],g[j]));ee.append(tuple(sorted((t[i],t[j]))))
  nb=np.array(nb);curl=np.array(curl)
  massloc=vol/20*(np.einsum("eij,fij->ef",nb,nb)+nb.sum(1)@nb.sum(1).T)*float(r["eps"])
  stiffloc=vol*curl@curl.T/float(r["mu"])
  for i,e in enumerate(ee):
   if e not in fmap:continue
   for j,f in enumerate(ee):
    if f not in fmap:continue
    row.append(fmap[e]);col.append(fmap[f]);mass.append(massloc[i,j]);stiff.append(stiffloc[i,j])
 N=len(free)
 K=coo_matrix((stiff,(row,col)),shape=(N,N)).toarray()
 M=coo_matrix((mass,(row,col)),shape=(N,N)).toarray()
 def native(kind):
  rs=matrices[(fixture,kind)]
  return coo_matrix(([float(r["value"]) for r in rs],([int(r["row"]) for r in rs],[int(r["column"]) for r in rs])),shape=(N,N)).toarray()
 matrix_error=max(np.max(abs(K-native("K"))),np.max(abs(M-native("M"))))
 assert matrix_error<1e-10
 ev,evec=eigh(K,M);cut=max(abs(ev))*1e-9
 pos=ev[ev>cut];nullity=int(np.sum(abs(ev)<=cut))
 assert nullity==len(xyz)-len(boundary_nodes)
 free_ids=[i for i,e in enumerate(all_edges) if e not in pec]
 interior=sorted(set(range(len(xyz)))-boundary_nodes);imap={x:i for i,x in enumerate(interior)}
 G=np.zeros((N,len(interior)))
 for i,(a,b) in enumerate(free):
  if a in imap:G[i,imap[a]]=-1
  if b in imap:G[i,imap[b]]=1
 assert np.max(abs(K@G),initial=0)<1e-10
 refs[fixture]=(K,M,pos[:3],free_ids,G,nullity,matrix_error,xyz,cr)
records=[]
for r in status:
 fixture,shift,limit=r["fixture"],r["shift_scale"],r["subspace_limit"]
 K,M,pos,free_ids,G,nullity,materr,xyz,cr=refs[fixture]
 count=int(r["mode_count"]);lambdas=[];values=[];reported=[];vectors=[]
 for i in range(count):
  rs=modes[(fixture,shift,limit,str(i))]
  full=np.array([float(s["value"]) for s in rs]);assert len(full)==len(edges[(fixture,)])
  assert np.max(abs(np.delete(full,free_ids)),initial=0)==0
  vectors.append(full[free_ids]);lambdas.append(float(rs[0]["lambda"]));reported.append(float(rs[0]["relative_residual"]))
  f=float(rs[0]["frequency_hz"]);assert abs(f-299792458/(2*math.pi)*math.sqrt(lambdas[-1]))<=1e-6
 if count:
  X=np.array(vectors).T;ev=np.array(lambdas);masserr=float(np.max(abs(X.T@M@X-np.eye(count))))
  ge=float(np.max(abs(G.T@M@X),initial=0))
  residual=np.linalg.norm(K@X-(M@X)*ev,axis=0)/((np.linalg.norm(K)+abs(ev)*np.linalg.norm(M))*np.linalg.norm(X,axis=0))
  err=float(np.max(abs(ev-pos[:count])));reconstruction=float(np.max(abs(residual-reported)))
  maxres=float(np.max(residual))
 else:masserr=ge=err=reconstruction=maxres=float("nan")
 qualified=r["status"]=="converged"
 if qualified:
  assert count==3 and int(r["nullspace"])==nullity
 if qualified and int(limit)>5:
  assert err<1e-6 and maxres<1.1e-9 and masserr<1e-8 and ge<1e-8
 records.append([fixture,shift,limit,r["status"],nullity,materr,err,maxres,masserr,ge,reconstruction])
 print(fixture,shift,limit,r["status"],"eig_abs_err",err,"residual",maxres,"mass",masserr,"grad",ge)
with open(out,"w",newline="") as f:
 w=csv.writer(f);w.writerow(["fixture","shift_scale","subspace_limit","status","nullity","matrix_max_abs_err","eigenvalue_abs_err","relative_residual","mass_orth_error","gradient_leak","residual_report_diff"]);w.writerows(records)
for fixture,(K,M,pos,free_ids,G,nullity,materr,xyz,cr) in refs.items():
 if "hetero" in fixture:continue
 L=xyz.max(0)-xyz.min(0);eps=float(cr[0]["eps"])
 vals=[]
 for i,j,k in itertools.product(range(4),repeat=3):
  nz=sum(x>0 for x in (i,j,k))
  if nz<2:continue
  value=math.pi**2*np.sum((np.array([i,j,k])/L)**2)/eps
  vals.extend([value]*(2 if nz==3 else 1))
 con=np.sort(vals)[:3]
 print("continuum",fixture,"discrete",pos,"exact",con,"relative",abs(pos-con)/con)
print("validated",len(records),"recorded cavity trials")
