"""Independent affine tetrahedron FEM, nonlinear residual gradient/Jacobian, holdout."""
import csv,sys,pathlib,collections
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import splu
d=pathlib.Path(sys.argv[1])
def group(f):
 out=collections.defaultdict(list)
 for r in csv.DictReader(open(d/f)):out[r['id']].append(r)
 return out
def fl(rows,keys):return np.array([[float(r[k]) for k in keys] for r in rows])
def it(rows,keys):return np.array([[int(r[k]) for k in keys] for r in rows])
ns=group('nodes.csv');cs=group('cells.csv');os=group('observations.csv');ts=group('trials.csv');hs=group('holdout.csv');ss=group('summary.csv');fs=group('fd.csv')
out=[];all_trials=[];fds=[]
for id,nr in ns.items():
 n,mode=map(int,id.split('_'));x=fl(nr,'xyz');N=len(x);c=cs[id];t=it(c,'abcd');g=it(c,['group']).ravel()
 p=x[t];vol=abs(np.linalg.det(p[:,1:]-p[:,:1]))/6
 grad=np.linalg.inv(np.concatenate([np.ones((len(t),4,1)),p],axis=2))[:,1:,:].transpose(0,2,1)
 Ke=vol[:,None,None]*np.einsum('tik,tjk->tij',grad,grad)
 row=np.repeat(t,4,axis=1).ravel();col=np.tile(t,(1,4)).ravel()
 K=[coo_matrix(((Ke*(g==j)[:,None,None]).ravel(),(row,col)),shape=(N,N)).tocsr() for j in range(2)]
 load=np.bincount(t.ravel(),np.repeat(vol/4,4),N)
 left=x[:,0]==0;right=x[:,0]==1;fixed=left|right;free=~fixed
 states=collections.defaultdict(list)
 for r in os[id]:states[int(r['state'])].append(r)
 summary=ss[id][0];reg=float(summary['regularization'])
 def evaluate(k,derivative=True,hold=False):
  A=K[0]*k[0]+K[1]*k[1];lu=splu(A[free][:,free].tocsc())
  def state(L,R,q):
   u=np.zeros(N);u[left]=L;u[right]=R;u[free]=lu.solve(q*load[free]-A[free][:,fixed]@u[fixed]);return u
  if hold:return state(305,315,10)
  J=0;G=np.zeros(2);jac=[]
  for s,rr in states.items():
   u=state(float(rr[0]['left']),float(rr[0]['right']),float(rr[0]['source']))
   idx=it(rr,['node']).ravel();target,weight=fl(rr,['value','weight']).T;res=u[idx]-target
   J+=.5*np.sum(weight*res**2)
   if derivative:
    # Independently differentiate physical solve per GROUP, not an adjoint.
    du=np.zeros((N,2))
    for j in range(2):du[free,j]=lu.solve(-(K[j]@u)[free])
    jac.extend(np.sqrt(weight)[:,None]*du[idx]);G+=(res*weight)@du[idx]
  R=.5*reg*np.sum(((np.array(k)-3)/7.2)**2)
  G+=reg*(np.array(k)-3)/7.2**2
  return (float(J+R),float(J),float(R),G,np.array(jac))
 old=float('inf')
 for r in ts[id]:
  k=[float(r['k0']),float(r['k1'])];J,data,rg,_,_=evaluate(k,False)
  native=float(r['J']);err=abs(J-native)
  assert err<1e-7,(id,r['iteration'],err)
  if r['accepted']=='1':
   assert native<old;old=native
  assert all(.8<=z<=8 for z in k)
  all_trials.append(dict(id=id,iteration=r['iteration'],backtrack=r['backtrack'],accepted=r['accepted'],native_objective=native,independent_objective=J,objective_error=err))
 k=np.array([float(summary['k0']),float(summary['k1'])]);J,data,rg,G,jac=evaluate(k)
 native_G=np.array([float(summary['g0']),float(summary['g1'])])
 errg=max(abs(G-native_G));assert errg<1e-7,(id,G,native_G)
 singular=np.linalg.svd(jac,compute_uv=False);sigma0,sigma1=singular
 if mode==1:assert sigma1<1e-10 and sigma0>0
 else:assert sigma1>1e-3
 uh=evaluate(k,hold=True);hrows=hs[id];idx=it(hrows,['node']).ravel();pred,exact=fl(hrows,['predicted','exact']).T
 holdref=max(abs(uh[idx]-pred));holdrmse=np.sqrt(np.mean((pred-exact)**2))
 assert holdref<1e-7
 for r in fs[id]:
  kk=np.array([float(r['k0']),float(r['k1'])]);j=int(r['parameter']);h=float(r['step']);a=kk.copy();b0=kk.copy();a[j]+=h;b0[j]-=h
  direct=evaluate(kk)[3][j];central=(evaluate(a,False)[0]-evaluate(b0,False)[0])/(2*h);native=float(r['adjoint']);nativefd=float(r['central'])
  assert max(abs(direct-native),abs(central-nativefd),abs(central-native))<1e-6,(id,j,direct,central,native,nativefd)
  fds.append(dict(id=id,parameter=j,independent_direct=direct,independent_fd=central,native_adjoint=native,native_fd=nativefd,adjoint_error=abs(direct-native),fd_error=abs(central-native)))
 out.append(dict(id=id,n=n,mode=mode,final_objective=J,max_gradient_error=errg,sigma_max=sigma0,sigma_min=sigma1,rank=int(sigma0>1e-10)+int(sigma1>1e-10),k0=k[0],k1=k[1],parameter_error=max(abs(k-[2,6])),holdout_max_reference_error=holdref,holdout_rmse=holdrmse))
for file,rows in [('oracle.csv',out),('trial_oracle.csv',all_trials),('fd_oracle.csv',fds)]:
 with open(d/file,'w') as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
print(f'{len(out)} independent inverse fits and holdouts, {len(all_trials)} trial objectives, {len(fds)} direct derivative/FD probes and observation Jacobian SVD')
