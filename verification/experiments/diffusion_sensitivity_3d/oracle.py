"""Independent sparse affine FEM / analytic average / central difference oracle.
Uses no native assembly or adjoint helper."""
import csv,sys,pathlib,collections
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve
from scipy.linalg import eigvalsh
d=pathlib.Path(sys.argv[1])
def group(file):
 out=collections.defaultdict(list)
 for r in csv.DictReader(open(d/file)):out[r['id']].append(r)
 return out
def fl(rows,keys):return np.array([[float(r[k]) for k in keys] for r in rows])
def it(rows,keys):return np.array([[int(r[k]) for k in keys] for r in rows])
ns=group('nodes.csv');cs=group('cells.csv');fs=group('fd.csv');ss=group('summary.csv')
out=[];fds=[]
for id,nrows in ns.items():
 n,mode=map(int,id.split('_'));x=fl(nrows,'xyz');w,u,lam=fl(nrows,['w','u','lambda']).T
 crows=cs[id];t=it(crows,'abcd');k,q,dk,dq=fl(crows,['k','q','dk','dq']).T
 N=len(x);p=x[t];vol=abs(np.linalg.det(p[:,1:]-p[:,:1]))/6
 grad=np.linalg.inv(np.concatenate([np.ones((len(t),4,1)),p],axis=2))[:,1:,:]
 # Independently compute exact affine tetrahedral basis Gram and load.
 Ke=vol[:,None,None]*np.einsum('tki,tkj->tij',grad,grad)
 wij=np.bincount(t.ravel(),np.repeat(vol/(4*.125),4),N);assert np.max(abs(w-wij))<1e-14
 row=np.repeat(t,4,axis=1).ravel();col=np.tile(t,(1,4)).ravel()
 A=coo_matrix(((Ke*k[:,None,None]).ravel(),(row,col)),shape=(N,N)).tocsr()
 b=np.bincount(t.ravel(),np.repeat(vol*q/4,4),N)
 fixed=(x[:,0]==0)|((x[:,0]==1)&(mode!=2));free=~fixed
 uc=np.zeros(N);uc[x[:,0]==0]=300
 if mode!=2:uc[x[:,0]==1]=310
 if mode==2:
  # Boundary faces on right, derive by face incidence independently.
  faces=collections.Counter(tuple(sorted(z[j] for j in range(4) if j!=i)) for z in t for i in range(4))
  for face,count in faces.items():
   if count!=1 or not np.all(x[list(face),0]==1):continue
   ids=np.array(face);pt=x[ids];area=np.linalg.norm(np.cross(pt[1]-pt[0],pt[2]-pt[0]))/2
   loc=3*area/12*(np.ones((3,3))+np.eye(3))
   A+=coo_matrix((loc.ravel(),(np.repeat(ids,3),np.tile(ids,3))),shape=(N,N)).tocsr()
   b[ids]+=3*310*area/3
 K=A[free][:,free]
 ref=uc.copy();ref[free]=spsolve(K,b[free]-A[free][:,fixed]@uc[fixed])
 lref=np.zeros(N);lref[free]=spsolve(K,w[free])
 # Independent exact derivative of A_ff u_f = b_f - A_fc u_c.
 gk=-np.einsum('ti,tij,tj->t',lref[t],Ke,ref[t])
 gq=vol/4*lref[t].sum(axis=1)
 err_u=float(max(abs(u-ref)));err_l=float(max(abs(lam-lref)))
 err_k=float(max(abs(dk-gk)));err_q=float(max(abs(dq-gq)))
 assert max(err_u,err_l)<1e-8 and max(err_k,err_q)<1e-8,(id,err_u,err_l,err_k,err_q)
 obj=float(w@ref);nativeJ=float(ss[id][0]['J']);assert abs(obj-nativeJ)<1e-8
 eig=eigvalsh(K.toarray());cond=eig[-1]/eig[0];assert eig[0]>0
 for r in fs[id]:
  param=r['parameter'];cell=int(r['cell']);h=float(r['step'])
  choose=np.ones(len(t),dtype=bool) if cell<0 else np.arange(len(t))==cell
  if param=='k':
   delta=coo_matrix(((Ke*choose[:,None,None]).ravel(),(row,col)),shape=(N,N)).tocsr()
   db=np.zeros(N);g=gk[choose].sum()
  else:
   delta=coo_matrix((N,N)).tocsr();db=np.bincount(t.ravel(),np.repeat(vol*choose/4,4),N);g=gq[choose].sum()
  jp=[]
  for sign in [1,-1]:
   M=A+sign*h*delta;rhs=b+sign*h*db;z=uc.copy()
   z[free]=spsolve(M[free][:,free],rhs[free]-M[free][:,fixed]@uc[fixed]);jp.append(w@z)
  finite=(jp[0]-jp[1])/(2*h)
  native=float(r['central'])
  assert abs(finite-native)<2e-6,(id,param,cell,h,finite,native)
  assert abs(float(r['adjoint'])-g)<1e-8
  fds.append(dict(id=id,parameter=param,cell=cell,step=h,independent_central=finite,native_central=native,adjoint=g,native_fd_error=abs(native-g),scipy_fd_error=abs(finite-g)))
 if mode==0:
  exactJ=305+20/(12*2);exactk=-20/(12*2**2);exactq=1/(12*2)
 elif mode==2:
  exactJ=300+13/2-20/12;exactk=-2.05+20/24;exactq=.175-1/12
 else:exactJ=exactk=exactq=float('nan')
 out.append(dict(id=id,n=n,mode=mode,objective=obj,J_analytic=exactJ,dk_sum=gk.sum(),dk_analytic=exactk,dq_sum=gq.sum(),dq_analytic=exactq,max_forward_error=err_u,max_adjoint_error=err_l,max_dk_error=err_k,max_dq_error=err_q,condition=cond))
for mode in [0,2]:
 values=[a for a in out if a['mode']==mode]
 for key,exact in [('objective','J_analytic'),('dk_sum','dk_analytic'),('dq_sum','dq_analytic')]:
  errors=[abs(a[key]-a[exact]) for a in values]
  assert errors[0]>errors[1]>errors[2],(mode,key,errors)
for name,rows in [('oracle.csv',out),('fd_oracle.csv',fds)]:
 with open(d/name,'w') as f:
  wr=csv.DictWriter(f,fieldnames=list(rows[0]));wr.writeheader();wr.writerows(rows)
print("Independent sparse direct",len(out),"meshes;",len(fds),"central perturbations; max gradient differences",max(a['max_dk_error'] for a in out),max(a['max_dq_error'] for a in out))
