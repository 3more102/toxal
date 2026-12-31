import csv,sys,collections,math
import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import eigsh
data=collections.defaultdict(lambda:collections.defaultdict(list))
for r in csv.reader(open(sys.argv[1])):data[int(r[1])][r[0]].append(r)
out=[];maxK=maxM=maxev=maxres=maxortho=maxspan=0;matrix_checks=0;mode_checks=0
for i,g in data.items():
 r=g['R'][0];kind=int(r[2]);L=float(r[3]);nx=int(r[4]);aspect=float(r[6]);scale=float(r[7]);nodes=int(r[8]);ne=int(r[9]);nf=int(r[10]);assert r[11]=='1',r
 xy=np.array([[float(a[3]),float(a[4])] for a in g['N']]);t=np.array([[int(a[3]),int(a[4]),int(a[5])] for a in g['T']]);eps=np.array([float(a[6]) for a in g['T']])
 # Independent topology and FEM interpolation, not local numerator formula:
 # shape functions from inverse linear interpolation system on normalized mesh.
 edges=collections.Counter(tuple(sorted((int(c[j]),int(c[(j+1)%3])))) for c in t for j in range(3))
 boundary=set(k for a,b in edges.items() if b==1 for k in a)
 free=np.array([j for j in range(nodes) if j not in boundary]);assert np.array_equal(free,np.array([int(z[3]) for z in g['F']]))
 imap={int(v):j for j,v in enumerate(free)};ii=[];jj=[];kk=[];mm=[]
 for ci,c in enumerate(t):
  z=(xy[c]-xy[c[0]])/scale
  D=np.column_stack([np.ones(3),z]);det=np.linalg.det(D);area=abs(det)/2
  coeff=np.linalg.inv(D);grad=coeff[1:,:]
  k=area*(grad.T@grad);m=eps[ci]*area*(np.ones((3,3))+np.eye(3))/12
  for a,na in enumerate(c):
   if na not in imap:continue
   for b,nb in enumerate(c):
    if nb not in imap:continue
    ii.append(imap[na]);jj.append(imap[nb]);kk.append(k[a,b]);mm.append(m[a,b])
 K=sp.coo_matrix((kk,(ii,jj)),shape=(nf,nf)).tocsr();M=sp.coo_matrix((mm,(ii,jj)),shape=(nf,nf)).tocsr()
 def native(tag):
  rows,cols,val=zip(*[(int(a[2]),int(a[3]),float(a[4])) for a in g[tag]])
  return sp.coo_matrix((val,(rows,cols)),shape=(nf,nf)).tocsr()
 NK,NM=native('K'),native('M')
 ek=float(np.max(abs((NK-K).data),initial=0));em=float(np.max(abs((NM-M).data),initial=0))
 maxK=max(maxK,ek);maxM=max(maxM,em);matrix_checks+=K.nnz+M.nnz
 assert ek<1e-10 and em<1e-13,(i,ek,em)
 e,v=eigsh(K,k=4,M=M,sigma=0,which='LM',tol=1e-12,v0=np.linspace(.1,1,nf))
 order=np.argsort(e);e=e[order];v=v[:,order]
 vals=np.array([float(a[3]) for a in g['E']]);k0=np.array([float(a[4]) for a in g['E']]);freq=np.array([float(a[5]) for a in g['E']])
 fields=np.zeros((nodes,4))
 for a in g['V']:fields[int(a[3]),int(a[2])]=float(a[4])
 assert np.max(abs(fields[list(boundary)]),initial=0)==0
 u=fields[free];gram=u.T@M@u;orth=float(np.max(abs(gram-np.eye(4))));maxortho=max(maxortho,orth)
 err=float(np.max(abs(vals-e)/e));maxev=max(maxev,err)
 res=[]
 for j in range(4):
  a=K@u[:,j];b=vals[j]*(M@u[:,j])
  res.append(np.linalg.norm(a-b)/(np.linalg.norm(a)+np.linalg.norm(b)))
  assert abs(k0[j]-math.sqrt(vals[j])/scale)/k0[j]<1e-14
  assert abs(freq[j]-299792458*k0[j]/(2*math.pi))/freq[j]<1e-14
  if j<3:assert abs(float(g['E'][j][7])-(vals[j+1]-vals[j])/vals[j])<1e-14
  else:assert g['E'][j][7]=='NA'
 maxres=max(maxres,max(res));assert max(res)<1e-8 and err<1e-8 and orth<1e-8,(i,err,max(res),orth)
 # Cluster-invariant spectral comparison, including true repeated eigenvalues
 # of the two disconnected identical mathematical cavity components.
 first=0;worst=0.
 while first<4:
  last=first+1
  while last<4 and abs(e[last]-e[first])<1e-8*e[first]:last+=1
  singular=np.linalg.svd(u[:,first:last].T@(M@v[:,first:last]),compute_uv=False)
  worst=max(worst,float(np.max(abs(singular-1))));first=last
 assert worst<1e-6,(i,worst,e,vals)
 maxspan=max(maxspan,worst);mode_checks+=4
 continuum=None
 if kind in (0,3):
  analytical=sorted((math.pi**2*scale**2/2*((a/(L*aspect))**2+(b/L)**2)) for a in range(1,10) for b in range(1,10) for _ in range(2 if kind==3 else 1))[:4]
  continuum=float((vals[0]-analytical[0])/analytical[0]);assert continuum>0
 out.append([i,kind,L,nx,aspect,nf,ek,em,err,max(res),orth,worst,continuum,vals[0],vals[1],vals[2],vals[3]])
with open(sys.argv[2],'w') as f:csv.writer(f).writerows(out)
print(f'cases={len(out)} matrix_comparisons={matrix_checks} modes={mode_checks} maxK={maxK:.6g} maxM={maxM:.6g} max_eigen_rel={maxev:.6g} max_residual={maxres:.6g} max_orthogonality={maxortho:.6g} max_cluster_singular_error={maxspan:.6g}')
print('square continuum fundamental relative errors',[(a[3],a[12]) for a in out[:5]],'refinement reduction',out[0][12]/out[4][12])
assert out[0][12]/out[4][12]>14 and len(out)==19
