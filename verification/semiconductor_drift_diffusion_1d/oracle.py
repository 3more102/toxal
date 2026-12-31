import os
for key in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS"):os.environ[key]="1"
import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import spsolve
from scipy.optimize import root
import csv,collections,sys,math
W=np.longdouble;Q=W('1.602176634e-19');KB=W('1.380649e-23');EPS=W('8.8541878128e-12')*W('11.7');NI=W('1e16');VT=KB*300/Q;L=W('1e-5');MN=W('.135');MP=W('.048')
def B(x):
 x=np.asarray(x,dtype=W);small=abs(x)<W('1e-5');out=np.empty_like(x)
 out[small]=1-x[small]/2+x[small]**2/12-x[small]**4/720
 out[~small]=x[~small]/np.expm1(x[~small]);return out
def Bd(x):
 x=np.asarray(x,dtype=W);small=abs(x)<W('1e-4');out=np.empty_like(x)
 y=x[small];out[small]=-W('.5')+y/6-y**3/180+y**5/5040
 y=x[~small];em=np.expm1(y);out[~small]=(em-y*(em+1))/(em*em);return out
def eq(d,alpha):
 u=np.arcsinh(d/2);n=len(d)-2
 def residual(u):return alpha*((u[1:-1]-u[:-2])+(u[1:-1]-u[2:]))+2*np.sinh(u[1:-1])-d[1:-1]
 scale=np.maximum(1,np.maximum(abs(d[1:-1]),alpha))
 for _ in range(100):
  r=residual(u);norm=np.max(abs(r/scale))
  if norm<1e-14:return u
  A=sp.diags([np.full(n-1,-alpha,dtype=float),np.array(2*alpha+2*np.cosh(u[1:-1]),float),np.full(n-1,-alpha,dtype=float)],[-1,0,1],format='csc')
  step=spsolve(A,-np.array(r,float))
  for j in range(40):
   tr=u.copy();tr[1:-1]+=W(.5)**j*step
   if np.max(abs(residual(tr)/scale))<norm:u=tr;break
  else:
   if norm<1e-10:return u
   raise ValueError('equilibrium reference stagnation')
 raise ValueError('equilibrium reference limit')
def full_reference(d,alpha,vl,vr,warm=None):
 u=eq(d,alpha)
 if warm is None:x=np.stack([u+np.linspace(vl,vr,len(d),dtype=W),u,-u],axis=1)
 else:x=warm.copy()
 x[0]=[u[0]+vl,u[0],-u[0]];x[-1]=[u[-1]+vr,u[-1],-u[-1]]
 n=len(d);m=n-2
 def eval(x,jac=False):
  u=x[:,0];en=np.exp(x[:,1]);hp=np.exp(x[:,2])
  # Independent simultaneous face equations and analytic block Jacobian.
  delta=np.diff(u);bp,bm=B(delta),B(-delta);dp,dm=Bd(delta),Bd(-delta)
  a,b=bp*en[1:],bm*en[:-1];c,e=bp*hp[:-1],bm*hp[1:]
  flux=np.stack([a-b,c-e],axis=1)
  dn=dp*en[1:]+dm*en[:-1];dh=dp*hp[:-1]+dm*hp[1:]
  der=np.zeros((n-1,2,2,3),dtype=W)
  der[:,0,0,0]=-dn;der[:,0,0,1]=-b;der[:,0,1,0]=dn;der[:,0,1,1]=a
  der[:,1,0,0]=-dh;der[:,1,0,2]=c;der[:,1,1,0]=dh;der[:,1,1,2]=-e
  sc=np.stack([np.maximum(W('1e-12'),np.maximum(abs(a),abs(b))),np.maximum(W('1e-12'),np.maximum(abs(c),abs(e)))],axis=1)
  r=np.zeros((m,3),dtype=W);scale=np.ones((m,3),dtype=W)
  r[:,0]=alpha*((u[1:-1]-u[:-2])+(u[1:-1]-u[2:]))+en[1:-1]-hp[1:-1]-d[1:-1]
  r[:,1:]=flux[1:]-flux[:-1]
  scale[:,0]=np.maximum.reduce([np.ones(m,dtype=W),np.full(m,alpha,dtype=W),abs(d[1:-1]),en[1:-1],hp[1:-1]])
  scale[:,1:]=np.maximum(sc[1:],sc[:-1])
  if not jac:return r/scale
  lower=np.zeros((m,3,3),dtype=W);center=np.zeros_like(lower);upper=np.zeros_like(lower)
  lower[:,0,0]=-alpha;upper[:,0,0]=-alpha;center[:,0,0]=2*alpha;center[:,0,1]=en[1:-1];center[:,0,2]=-hp[1:-1]
  lower[:,1:,:]=-der[:-1,:,0,:];center[:,1:,:]=der[1:,:,0,:]-der[:-1,:,1,:];upper[:,1:,:]=der[1:,:,1,:]
  ii=[];jj=[];vv=[];row=np.arange(m)[:,None,None]*3+np.arange(3)[None,:,None]
  for offset,block in [(-1,lower),(0,center),(1,upper)]:
   block=block/scale[:,:,None]
   col=(np.arange(m)+offset)[:,None,None]*3+np.arange(3)[None,None,:]
   take=np.broadcast_to((col>=0)&(col<3*m),block.shape)&(block!=0)
   ii.extend(np.broadcast_to(row,block.shape)[take]);jj.extend(np.broadcast_to(col,block.shape)[take]);vv.extend(np.array(block[take],float))
  J=sp.coo_matrix((vv,(ii,jj)),shape=(3*m,3*m)).tocsc()
  return r/scale,J
 for iteration in range(80):
  r,J=eval(x,True);norm=np.max(abs(r))
  if norm<3e-12:return x,iteration,float(norm)
  step=spsolve(J,-np.array(r,float).ravel()).reshape(m,3)
  if not np.all(np.isfinite(step)):break
  for j in range(40):
   z=x.copy();z[1:-1]+=W(.5)**j*step
   if np.max(abs(z))>80:continue
   new=np.max(abs(eval(z)))
   if new<norm:znew=z;break
  else:break
  x=znew
 if norm<1e-9:return x,iteration,float(norm)
 raise ValueError(f'independent full Newton failed {norm}')
def reduced_reference(d,alpha,vl,vr):
 # Independent global nonlinear root (not alternating transport/Poisson).
 # At any potential, eliminate the two linear SG continuity systems by
 # exact series resistances. scipy root uses its own finite-difference
 # Jacobian and trust-region strategy for the coupled target residual.
 equilibrium=eq(d,alpha);n=len(d);sc=np.maximum(1,np.maximum(alpha,abs(d[1:-1])))
 def state(u,l,r):
  bp=B(np.diff(u));gn=1/(bp*np.exp(u[1:]));gp=1/(bp*np.exp(-u[:-1]))
  def profile(z,left,right):
   f=np.r_[W(0),np.cumsum(z,dtype=W)]
   back=np.r_[np.cumsum(z[::-1],dtype=W)[::-1],W(0)]
   a=(left*back+right*f)/f[-1];a[0]=left;a[-1]=right
   return a
  aa=profile(gn,np.exp(-l),np.exp(-r));bb=profile(gp,np.exp(l),np.exp(r))
  return np.column_stack([u,np.log(aa)+u,np.log(bb)-u])
 def solve(l,r,guess):
  left=equilibrium[0]+l;right=equilibrium[-1]+r
  def evaluate(z):
   u=np.r_[left,np.array(z,dtype=W),right];s=state(u,l,r)
   res=alpha*((u[1:-1]-u[:-2])+(u[1:-1]-u[2:]))+np.exp(s[1:-1,1])-np.exp(s[1:-1,2])-d[1:-1]
   return np.array(res/sc,float)
  z=np.array(guess[1:-1],float)
  if np.max(abs(evaluate(z)))<1e-13:return state(np.r_[left,np.array(z,dtype=W),right],l,r),0
  res=root(evaluate,z,method='hybr',options={'xtol':1e-10,'maxfev':max(1000,3*n)})
  error=np.max(abs(evaluate(res.x)))
  if not np.all(np.isfinite(res.x)) or error>1e-10:raise ValueError(f'reduced root failed {error}')
  return state(np.r_[left,np.array(res.x,dtype=W),right],l,r),int(res.nfev)
 try:return solve(vl,vr,equilibrium+np.linspace(vl,vr,n,dtype=W))
 except ValueError:
  x=np.column_stack([equilibrium,equilibrium,-equilibrium]);fraction=W(0);step=W('.125');its=0
  while fraction<1:
   f=min(W(1),fraction+step);guess=x[:,0]+np.linspace(vl*(f-fraction),vr*(f-fraction),n,dtype=W)
   try:y,nit=solve(vl*f,vr*f,guess)
   except ValueError:
    step/=2
    if step<W('1e-4'):raise
    continue
   x=y;its+=nit;fraction=f;step=min(W(1),step*W('1.5'))
  return x,its
def curr(u,vl,vr,dx):
 # Independent exact scalar series resistance of each SG face, evaluated
 # from independently solved electrostatic state.
 den_n=np.sum(1/(B(np.diff(u))*np.exp(u[1:])))
 den_p=np.sum(1/(B(np.diff(u))*np.exp(-u[:-1])))
 return Q*NI*MN*VT/dx*np.exp(-vl)*np.expm1(vl-vr)/den_n, -Q*NI*MP*VT/dx*np.exp(vl)*np.expm1(vr-vl)/den_p
data=collections.defaultdict(lambda:collections.defaultdict(list))
for a in csv.reader(open(sys.argv[1])):data[int(a[1])][a[0]].append(a)
out=[];success=failed=0;max_u=max_log=max_j=max_q=max_flux=0.;mesh=collections.defaultdict(list)
for id,g in data.items():
 r=g['R'][0];kind,n=int(r[2]),int(r[3]);vl,vr=W(r[4])/VT,W(r[5])/VT;cap=int(r[6]);ok=bool(int(r[7]));d=np.array([W(a[3])/NI for a in g['D']],dtype=W)
 dx=L/(n-1);alpha=EPS*VT/(Q*NI*dx*dx)
 if not ok:
  failed+=1;assert not g['V'] and not g['F'];out.append([id,kind,n,r[4],r[5],0,int(r[8]),None,None,None,None,None,None]);continue
 success+=1;assert len(g['V'])==n and len(g['F'])==n-1
 v=np.array([[W(a[i]) for i in [4,5,6]] for a in g['V']],dtype=W)
 actual=np.column_stack([v[:,0]/VT,np.log(v[:,1]/NI),np.log(v[:,2]/NI)])
 # Independent full coupled log-carrier Newton, no native initial field.
 ref,its=reduced_reference(d,alpha,vl,vr);rr=0
 if n<=129:
  full,_,rr=full_reference(d,alpha,vl,vr,ref)
  assert np.max(abs(full-ref))<2e-7,(id,np.max(abs(full-ref)),rr)
 print('case',id,'reference calls',its,flush=True)
 du=float(np.max(abs(actual[:,0]-ref[:,0])));dc=float(np.max(abs(actual[:,1:]-ref[:,1:])))
 jn,jp=curr(ref[:,0],vl,vr,dx);an,ap=W(r[16]),W(r[17]);cerr=float(max(abs(jn-an),abs(jp-ap))/max(W('1e-9'),abs(jn),abs(jp)))
 rho=Q*NI*(d+np.exp(actual[:,2])-np.exp(actual[:,1]));E=-VT*np.diff(actual[:,0])/dx
 charge=dx*(np.sum(rho[1:-1])+(rho[0]+rho[-1])/2)
 ql=EPS*E[0]-dx*rho[0]/2;qr=-EPS*E[-1]-dx*rho[-1]/2
 qerr=float(abs(ql+qr+charge)/max(Q*NI*L,abs(ql)+abs(qr)+dx*np.sum(abs(rho))))
 assert abs(ql-W(r[19]))<1e-10*max(W('1e-9'),abs(ql));assert abs(qr-W(r[20]))<1e-10*max(W('1e-9'),abs(qr))
 # Independent returned double-face SG evaluation and flux comparison.
 fl=[]
 for j in range(n-1):
  dz=actual[j+1,0]-actual[j,0];bp,bm=B(dz),B(-dz)
  a,b=bp*np.exp(actual[j+1,1]),bm*np.exp(actual[j,1]);c,e=bp*np.exp(actual[j,2]),bm*np.exp(actual[j+1,2])
  fn=Q*NI*MN*VT/dx;fp=Q*NI*MP*VT/dx
  facen,facep=W(g['F'][j][4]),W(g['F'][j][5])
  fl.append(max(abs(facen/fn-(a-b))/max(1,abs(a),abs(b)),abs(facep/fp-(c-e))/max(1,abs(c),abs(e))))
 ferr=float(max(fl));max_u=max(max_u,du);max_log=max(max_log,dc);max_j=max(max_j,cerr);max_q=max(max_q,qerr);max_flux=max(max_flux,ferr)
 assert du<2e-7 and dc<2e-7 and cerr<2e-6 and qerr<1e-7 and ferr<1e-10,(id,du,dc,cerr,qerr,ferr,rr)
 if kind==0:
  nc=(d[0]+np.hypot(d[0],2))/2;pc=1/nc
  exact=-Q*NI*(MN*nc+MP*pc)*VT*(vr-vl)/L
  assert abs(an+ap-exact)<W('1e-9')*max(1,abs(exact))
 if vl==vr:assert an==ap==0
 if kind==1 and float(r[5]) in (-.15,.15):mesh[float(r[5])].append((n,float(an+ap)))
 out.append([id,kind,n,r[4],r[5],1,int(r[8]),du,dc,cerr,qerr,ferr,its,float(an+ap)])
with open(sys.argv[2],'w') as f:csv.writer(f).writerows(out)
print(f'cases={len(out)} qualified={success} failed={failed} max_u={max_u:.8g} max_log_carrier={max_log:.8g} max_current_rel={max_j:.8g} max_charge_norm={max_q:.8g} max_face_flux_norm={max_flux:.8g}')
for bias,values in mesh.items():
 fine=values[-1][1];err=[(n,abs(j-fine)) for n,j in values[:-1]];print('mesh',bias,values,'errors',err);assert err[0][1]>err[-1][1]*10
eqcase=data[17];d=np.array([W(a[3])/NI for a in eqcase['D']],dtype=W);dx=L/(len(d)-1);alpha=EPS*VT/(Q*NI*dx*dx)
u0=eq(d,alpha)
g0=-Q*NI/dx*(MN/np.sum(1/(B(np.diff(u0))*np.exp(u0[1:])))+MP/np.sum(1/(B(np.diff(u0))*np.exp(-u0[:-1]))))
jplus=W(data[38]['R'][0][18]);jminus=W(data[37]['R'][0][18])
fd=(jplus-jminus)/W('2e-5');low=float(abs(fd-g0)/abs(g0))
gauge=np.array([W(a[4]) for a in data[39]['V']])-np.array([W(a[4]) for a in eqcase['V']])
gaugeerr=float(np.max(abs(gauge-W('.05'))))
print('low-field relative conductance error',low,'common gauge max V error',gaugeerr)
assert low<1e-6 and gaugeerr<1e-8 and failed>=1 and success>=40
