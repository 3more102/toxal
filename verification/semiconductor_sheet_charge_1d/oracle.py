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
for a in csv.reader(open(sys.argv[1])):data[int(a[1])][a[0]].append(a[2:])
rows=[];maxu=maxlog=maxcurr=maxaudit=maxref=0.;qualified=failed=full_count=0;mesh=[]
for cid,g in sorted(data.items()):
 r=g['R'][0];n,kind=map(int,r[:2]);vl=W(r[2])/VT;vr=W(r[3])/VT;mag=float(r[4]);short=int(r[5]);ok,audit=map(int,r[6:8])
 dx=L/(n-1);d=np.array([W(a[1])/NI for a in g['D']],dtype=W);sheet=np.zeros(n,dtype=W)
 for a in g['S']:sheet[int(a[0])]=W(a[1])
 effective=d+sheet/(Q*NI*dx)
 if not ok:
  assert short and not audit and not g['N'] and not g['F'];failed+=1;continue
 assert audit
 qualified+=1
 ref,_=reduced_reference(effective,EPS*VT/(Q*NI*dx*dx),vl,vr)
 full,_,norm=full_reference(effective,EPS*VT/(Q*NI*dx*dx),vl,vr)
 full_count+=1;maxref=max(maxref,float(np.max(abs(full-ref))))
 dataN=np.array(g['N'],dtype=W);dataF=np.array(g['F'],dtype=W);u=dataN[:,2]/VT;en=dataN[:,3]/NI;hp=dataN[:,4]/NI
 actual=np.column_stack([u,np.log(en),np.log(hp)])
 eu=float(np.max(abs(actual[:,0]-ref[:,0])));el=float(np.max(abs(actual[:,1:]-ref[:,1:])))
 assert eu<1e-7 and el<1e-7,(cid,eu,el)
 jn,jp=curr(ref[:,0],vl,vr,dx)
 expected=np.array([jn+jp,jn,jp],dtype=W);actualj=np.array(r[9:12],dtype=W)
 jscale=max(W(1),np.max(abs(expected)));jc=float(np.max(abs(expected-actualj))/jscale);assert jc<1e-7
 # Independent charge bookkeeping using actual returned fields, not
 # the effective doping source. Discrete displacement sign is +x.
 b=Q*NI*dx*(d+hp-en);b[[0,-1]]/=2
 D=EPS*dataF[:,1];ql=W(r[12]);qr=W(r[13])
 total=ql+qr+np.sum(b)+np.sum(sheet)
 scale=max(Q*NI*L,abs(ql)+abs(qr)+np.sum(abs(b))+np.sum(abs(sheet)))
 qa=max(abs(np.sum(b)-W(r[14])),abs(np.sum(sheet)-W(r[15])),abs(total-W(r[16])))/scale
 for a in g['I']:
  i=int(a[0]);v=np.array(a[1:],dtype=W)
  Dl,Dr=D[i-1],D[i];jump=Dr-Dl-b[i]-sheet[i]
  lb=sum(b[:i],W(0));ls=sum(sheet[:i],W(0));rb=sum(b[i+1:],W(0));rs=sum(sheet[i+1:],W(0))
  left=ql+lb+ls-Dl;right=qr+rb+rs+Dr
  expectedQ=np.array([sheet[i],b[i],Dl,Dr,jump,lb,ls,rb,rs,left,right],dtype=W)
  nativeQ=v[[1,2,3,4,5,7,8,9,10,11,12]]
  err=float(np.max(abs(expectedQ-nativeQ))/scale)
  qa=max(qa,err)
  jn_jump=dataF[i,2]-dataF[i-1,2];jp_jump=dataF[i,3]-dataF[i-1,3]
  assert max(abs(jn_jump-v[14]),abs(jp_jump-v[15]))<1e-9*max(W(1),max(abs(actualj)))
  assert max(v[6],v[13],v[16])<1e-7
 assert qa<1e-10,(cid,qa)
 assert float(r[17])<1e-7 and float(r[18])<1e-7
 if vl==vr:assert actualj[0]==0 and float(r[19])<1e-10
 maxu=max(maxu,eu);maxlog=max(maxlog,el);maxcurr=max(maxcurr,jc);maxaudit=max(maxaudit,float(qa))
 linerr=0.
 if kind==0 and mag==.001:
  debye=np.sqrt(EPS*VT/(2*Q*NI))
  exact=sheet[n//2]*debye/(2*EPS)*np.tanh(L/(2*debye))
  linerr=float(abs(dataN[n//2,2]-exact));mesh.append((n,linerr,float(dataN[n//2,2]),float(exact)))
 if kind==3:assert np.max(abs(u))<1e-9 and abs(np.sum(b)+np.sum(sheet))<1e-15
 rows.append([cid,n,kind,mag,eu,el,jc,float(qa),float(r[17]),float(r[18]),float(r[19]),linerr,float(dataN[n//2,2]),float(actualj[0])])
with open(sys.argv[2],'w') as f:
 w=csv.writer(f);w.writerow(['case','n','kind','sheet_factor','u_max','log_carrier_max','current_relative_error','audit_reconstruction_relative_error','global_defect_norm','contact_neutrality','equilibrium_log_mass_action','small_signal_continuum_error_V','center_phi_V','total_current']);w.writerows(rows)
print('qualified',qualified,'failed',failed,'independent reduced and full sparse solutions',qualified,full_count,'max u',maxu,'max logs',maxlog,'max currents',maxcurr,'max audit reconstruction',maxaudit,'independent ref max',maxref)
print('small signal continuum refinement',mesh)
assert len(mesh)==5 and mesh[-1][1]<mesh[0][1]/20
