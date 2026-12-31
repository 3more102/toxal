import csv,sys,collections,math,os
# Deterministic independent sparse oracle thread settings.
for key in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS"):os.environ[key]="1"
import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import spsolve
from numpy.polynomial.legendre import leggauss
data=collections.defaultdict(lambda:collections.defaultdict(list))
for r in csv.reader(open(sys.argv[1])):data[int(r[1])][r[0]].append(r)
def quadrature(n):
 x,w=leggauss(n);x=(x+1)/2;w=w/2
 out=[];weights=[]
 for i,u in enumerate(x):
  for j,v in enumerate(x):
   for k,z in enumerate(x):
    out.append([(1-u)*(1-v)*(1-z),u,(1-u)*v,(1-u)*(1-v)*z]);weights.append(w[i]*w[j]*w[k]*(1-u)**2*(1-v))
 return np.array(out),np.array(weights)
Q,W=quadrature(6);Q4,W4=quadrature(4)
EIDX=[(0,1),(0,2),(0,3),(1,2),(1,3),(2,3)]
rows=[];matrix_checks=0;success=0;failure=0;maxK=maxM=maxsol=maxres=maxpower=0.;loss_red=[]
for n,g in data.items():
 r=g['R'][0];L=float(r[2]);ne=int(r[4]);nf=int(r[6]);xy=np.array([[float(a[3]),float(a[4]),float(a[5])] for a in g['N']]);t=np.array([[int(a[k]) for k in range(3,7)] for a in g['T']])
 edges=np.array([[int(a[3]),int(a[4])] for a in g['E']]);F=np.array([complex(float(a[5]),float(a[6])) for a in g['E']]);idx={tuple(a):i for i,a in enumerate(edges)}
 face=collections.Counter(tuple(sorted(tet[j] for j in range(4) if j!=omit)) for tet in t for omit in range(4));bedges=set(tuple(sorted((f[i],f[j]))) for f,c in face.items() if c==1 for i in range(3) for j in range(i+1,3))
 free=np.array([i for i,a in enumerate(edges) if tuple(a) not in bedges]);assert np.array_equal(free,np.array([int(a[3]) for a in g['I']]))
 imap=np.full(len(edges),-1);imap[free]=np.arange(nf)
 # Independent interpolation-system gradients, explicit edge orientation.
 coords=xy[t];D=np.concatenate([np.ones((ne,4,1)),(coords-coords[:,0:1,:])/L],axis=2)
 det=np.abs(np.linalg.det(D))*L**3;vol=det/6;grad=np.linalg.inv(D)[:,1:,:].transpose(0,2,1)/L
 ids=np.array([[idx[tuple(sorted((tet[i],tet[j])))] for i,j in EIDX] for tet in t])
 signs=np.array([[1 if tet[i]<tet[j] else -1 for i,j in EIDX] for tet in t])
 curl=np.stack([2*np.cross(grad[:,i],grad[:,j])*signs[:,a,None] for a,(i,j) in enumerate(EIDX)],axis=1)
 Kl=vol[:,None,None]*np.einsum('eid,ejd->eij',curl,curl)
 Ml=np.zeros((ne,6,6))
 for a,(i,j) in enumerate(EIDX):
  for b,(k,l) in enumerate(EIDX):
   integ=lambda a,b:vol*(2 if a==b else 1)/20
   dot=lambda a,b:np.einsum('ed,ed->e',grad[:,a],grad[:,b])
   Ml[:,a,b]=2*signs[:,a]*signs[:,b]*(integ(i,k)*dot(j,l)-integ(i,l)*dot(j,k)-integ(j,k)*dot(i,l)+integ(j,l)*dot(i,k))
 ri=np.broadcast_to(imap[ids][:,:,None],(ne,6,6));ci=np.broadcast_to(imap[ids][:,None,:],(ne,6,6));take=(ri>=0)&(ci>=0)
 K=sp.coo_matrix((Kl[take],(ri[take],ci[take])),shape=(nf,nf)).tocsr();M=sp.coo_matrix((Ml[take],(ri[take],ci[take])),shape=(nf,nf)).tocsr()
 def native(tag):
  i,j,v=zip(*[(int(a[2]),int(a[3]),float(a[4])) for a in g[tag]])
  return sp.coo_matrix((v,(i,j)),shape=(nf,nf)).tocsr()
 NK,NM=native('K'),native('M')
 ek=float(np.max(abs((NK-K).data),initial=0)/np.max(abs(K.data)));em=float(np.max(abs((NM-M).data),initial=0)/np.max(abs(M.data)))
 maxK=max(maxK,ek);maxM=max(maxM,em);matrix_checks+=K.nnz+M.nnz
 assert ek<1e-11 and em<1e-11,(n,ek,em)
 def basis(q):
  return np.stack([(q[None,:,i,None]*grad[:,None,j,:]-q[None,:,j,None]*grad[:,None,i,:])*signs[:,None,a,None] for a,(i,j) in enumerate(EIDX)],axis=2)
 B=basis(Q);pts=np.einsum('qa,ead->eqd',Q,coords)
 lam=2*math.pi**2/L**2;source=lam*np.sin(math.pi*pts[:,:,0]/L)*np.sin(math.pi*pts[:,:,1]/L)
 exact_load=np.zeros(len(edges))
 localF=det[:,None]*np.einsum('q,eq,eqj->ej',W,source,B[:,:,:,2])
 np.add.at(exact_load,ids.ravel(),localF.ravel())
 sourceerr=float(np.linalg.norm(F-exact_load)/np.linalg.norm(exact_load))
 del B,pts
 B4=basis(Q4);pts4=np.einsum('qa,ead->eqd',Q4,coords);shape=np.sin(math.pi*pts4[:,:,0]/L)*np.sin(math.pi*pts4[:,:,1]/L)
 bysid=collections.defaultdict(list)
 for a in g['V']:bysid[int(a[2])].append(a)
 for a in g['S']:
  sid=int(a[2]);ratio,tau,k=map(float,a[3:6]);maxit=int(a[6]);converged=bool(int(a[8]));x=np.array([complex(float(v[4]),float(v[5])) for v in bysid[sid]])
  assert np.max(abs(x[imap<0]),initial=0)==0
  A=K-k*k*(1+1j*tau)*M;b=F[free];u=x[free]
  ref=spsolve(A.tocsc(),b)
  err=float(np.linalg.norm(u-ref)/np.linalg.norm(ref));res=float(np.linalg.norm(A@u-b)/np.linalg.norm(b))
  src=-np.vdot(u,b).imag/(2*k*299792458*(1/(8.8541878128e-12*299792458**2)))
  loss=tau*k*k*np.vdot(u,M@u).real/(2*k*299792458*(1/(8.8541878128e-12*299792458**2)))
  native_src,native_op,native_cell=map(float,a[11:14])
  powererr=max(abs(src-native_src),abs(loss-native_op),abs(loss-native_cell))/max(abs(loss),abs(src),1e-300)
  assert powererr<1e-9,(n,sid,powererr)
  if maxit==1:
   assert not converged;failure+=1
  else:
   assert converged and err<2e-6 and res<1e-8 and src>0 and loss>0,(n,sid,err,res,converged,src,loss)
   success+=1;maxsol=max(maxsol,err);maxres=max(maxres,res);maxpower=max(maxpower,powererr)
  # Exact continuum smooth manufactured cavity mode, not measured field.
  amp=lam/(lam-k*k*2*(1+1j*tau))
  ef=np.einsum('eqjd,ej->eqd',B4,x[ids]);exact=np.zeros_like(ef);exact[:,:,2]=amp*shape
  err2=np.sum(det[:,None]*W4[None,:]*np.sum(abs(ef-exact)**2,axis=2));den=np.sum(det[:,None]*W4[None,:]*abs(amp*shape)**2)
  l2=float(np.sqrt(err2/den))
  overlap=np.sum(det[:,None]*W4[None,:]*shape*ef[:,:,2])/np.sum(det[:,None]*W4[None,:]*shape**2)
  rows.append([n,sid,ratio,tau,int(converged),nf,sourceerr,err,res,powererr,l2,abs(overlap),abs(amp)])
with open(sys.argv[2],'w') as f:csv.writer(f).writerows(rows)
print(f'meshes={len(data)} qualified={success} budget_holds={failure} matrix_entries={matrix_checks} relative_K={maxK:.6g} relative_M={maxM:.6g} max_solution_rel={maxsol:.6g} max_residual={maxres:.6g} max_power_rel={maxpower:.6g}')
for ratio in [.8,1.,1.2]:
 q=[r for r in rows if r[2]==ratio and r[3]==.2 and r[4]]
 print('ratio',ratio,'field L2',[(r[0],r[10]) for r in q],'refinement',q[0][10]/q[-1][10]);assert q[0][10]>q[-1][10]*2.
print('source load error',[(n,next(r[6] for r in rows if r[0]==n)) for n in data])
assert success==18 and failure==1
