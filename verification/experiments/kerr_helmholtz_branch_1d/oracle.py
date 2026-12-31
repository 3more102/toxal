import os,sys,csv,collections
for k in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS"):os.environ[k]="1"
from pathlib import Path
import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.optimize import root,minimize_scalar
from scipy.linalg import svdvals
from scipy.integrate import solve_ivp
p=Path(sys.argv[1]);out=Path(sys.argv[2]);out.mkdir(exist_ok=True,parents=True)
def tab(n):return list(csv.DictReader(open(p/n)))
def group(rows,*keys):
 d=collections.defaultdict(list)
 for a in rows:d[tuple(int(a[k])for k in keys)].append(a)
 return d
fields=group(tab('fields.csv'),'case','point');cells=group(tab('cells.csv'),'case');points=group(tab('points.csv'),'case')
q,w=leggauss(5);q=(q+1)/2;w=w/2;B=np.array([1-q,q])
def pck(E,l):return np.r_[np.stack((E.real,E.imag),axis=1).ravel(),l]
def unp(x):return x[:-1:2]+1j*x[1:-1:2],x[-1]
def dot(x,y):return np.dot(x[:-1],y[:-1])/((len(x)-1)//2)+x[-1]*y[-1]
def assemble(xx,eps,chi,ni,nt,E,l):
 n=len(xx);h=np.diff(xx);ids=np.arange(n-1);res=np.zeros(n,complex);weight=np.zeros(n);fl=np.zeros(n,complex)
 u=E[:-1,None]*B[0]+E[1:,None]*B[1];c=chi[:,None]*l
 f=(eps[:,None]+c*abs(u)**2)*u
 for a in range(2):
  ii=ids+a;res[ii]+=(1 if a==0 else -1)*(E[:-1]-E[1:])/h-h*(f@(w*B[a]));weight[ii]+=h/2
  fl[ii]-=h*((chi[:,None]*abs(u)**2*u)@(w*B[a]))
 res[0]+=-1j*ni*E[0]+2j*ni;res[-1]+=-1j*nt*E[-1];weight[0]=max(weight[0],1.);weight[-1]=max(weight[-1],1.)
 # Independent Wirtinger blocks using five-point exact quadrature.
 C=eps[:,None]+2*c*abs(u)**2;D=c*u**2;J=np.zeros((2*n,2*n))
 for a in range(2):
  for b in range(2):
   shape=w*B[a]*B[b];A=(1 if a==b else -1)/h-h*(C@shape);Z=-h*(D@shape);one=A+Z;imag=1j*(A-Z);i=2*(ids+a);j=2*(ids+b)
   J[i,j]+=one.real;J[i,j+1]+=imag.real;J[i+1,j]+=one.imag;J[i+1,j+1]+=imag.imag
 for i,v in [(0,ni),(2*n-2,nt)]:J[i,i+1]+=v;J[i+1,i]-=v
 rowweight=np.repeat(weight,2)
 return pck(res,0)[:-1]/rowweight,J/rowweight[:,None],pck(fl,0)[:-1]/rowweight,np.max(abs(res)/weight)
def augmentation(J,L,normal,n):
 scale=np.sqrt(n);A=np.zeros((2*n+1,2*n+1));A[:-1,:-1]=J*scale;A[:-1,-1]=L;A[-1,:-1]=normal[:-1]/scale;A[-1,-1]=normal[-1];return A
stats=[];folds=[];three=[];maxr=maxroot=maxt=maxcond=maxarc=maxfd=0.;total=0;continuum_roots=None
for sr in tab('summary.csv'):
 c=int(sr['case']);N=int(sr['N']);n=N+1;ni=float(sr['ni']);nt=float(sr['nt']);fam=int(sr['family']);es=np.array([float(r['eps'])for r in cells[(c,)]]);cs=np.array([float(r['chi'])for r in cells[(c,)]])
 X=[];T=[];F=points[(c,)]
 for j,a in enumerate(F):
  rr=fields[(c,j)];xx=np.array([float(r['x'])*2*np.pi/600e-9 for r in rr]);E=np.array([complex(float(r['re']),float(r['im']))for r in rr]);dE=np.array([complex(float(r['tr']),float(r['ti']))for r in rr])
  X.append(pck(E,float(a['fraction'])));T.append(pck(dE,float(a['tangent_fraction'])))
 def ev(x):
  e,l=unp(x);return assemble(xx,es,cs,ni,nt,e,l)
 for j,(x,t,a)in enumerate(zip(X,T,F)):
  f,J,L,r=ev(x);maxr=max(maxr,r);assert r<1e-8,(c,j,r)
  if j%5==0:
   h=1e-4;xp=x.copy();xm=x.copy();xp[-1]+=h;xm[-1]-=h
   fd=(ev(xp)[0]-ev(xm)[0])/(2*h);ee=np.linalg.norm(fd-L)/max(np.linalg.norm(L),1e-300);maxfd=max(maxfd,ee);assert ee<1e-7 or np.linalg.norm(L)==0
  normal=np.r_[np.zeros(2*n),1.] if j==0 else T[j-1];A=augmentation(J,L,normal,n)
  rhs=np.r_[np.zeros(2*n),1.];it=np.linalg.solve(A,rhs);it[:-1]*=np.sqrt(n);it/=np.sqrt(dot(it,it))
  if dot(normal,it)<0:it=-it
  te=np.max(abs(it-t));maxt=max(maxt,te);assert te<1e-7,(c,j,te)
  td=np.max(abs(J@t[:-1]+L*t[-1]))
  cd=0.;nativecond=float(a['condition'])
  if nativecond:
   cond=np.linalg.cond(A,np.inf);cd=abs(cond-nativecond)/cond;maxcond=max(maxcond,cd);assert cd<1e-6,(c,j,cd)
  else:cond=0.
  rootdiff=0.;arc=0.
  if j>0:
   step=float(a['step']);pred=X[j-1]+step*T[j-1];arc=abs(dot(normal,x-pred));maxarc=max(maxarc,arc)
   assert arc<2e-8 and np.sqrt(dot(x-pred,x-pred))<=step*(1+1e-8)
   scale=np.r_[np.full(2*n,np.sqrt(n)),1.]
   def fun(y):
    z=y*scale;f,_,_,_=ev(z);return np.r_[f,dot(normal,z-pred)]
   def jac(y):
    z=y*scale;_,JJ,LL,_=ev(z);return augmentation(JJ,LL,normal,n)
   fit=root(fun,pred/scale,jac=jac,tol=2e-10)
   z=fit.x*scale
   assert np.max(abs(fun(fit.x)))<1e-8,(c,j,fit.message)
   rootdiff=np.max(abs(z-x));maxroot=max(maxroot,rootdiff);assert rootdiff<2e-6,(c,j,rootdiff)
  stats.append([c,j,r,te,td,cond,nativecond,cd,arc,rootdiff])
 turns=[i for i in range(1,len(T))if T[i-1][-1]*T[i][-1]<0]
 assert len(turns)==int(sr['reversals']);total+=len(X)
 if fam==0:
  assert len(turns)==2
  # Independently parameterize the same local curve by a nonvanishing
  # field component near each turn, then optimize lambda on that segment.
  for k,i in enumerate(turns):
   left,right=X[i-1],X[i];pick=int(np.argmax(abs(T[i-1][:-1])+abs(T[i][:-1])))
   a0,b0=left[pick],right[pick]
   def coordinate(v):
    u=(v-a0)/(b0-a0);seed=(1-u)*left+u*right
    def fn(z):
     ff,_,_,_=ev(z);return np.r_[ff,z[pick]-v]
    def jac(z):
     _,J,L,_=ev(z);return np.vstack((np.column_stack((J,L)),np.eye(2*n+1)[pick]))
    z=root(fn,seed,jac=jac,tol=2e-11).x;assert np.max(abs(fn(z)))<1e-8
    return z
   sign=-1 if k==0 else 1
   fit=minimize_scalar(lambda v:sign*coordinate(v)[-1],bounds=tuple(sorted((a0,b0))),method='bounded',options={'xatol':1e-12})
   z=coordinate(fit.x);_,J,L,r=ev(z);sing=svdvals(J);ratio=sing[-1]/sing[0]
   folds.append([c,N,k,z[-1],z[pick],ratio,r]);assert ratio<1e-6,(c,k,ratio)
  # Fixed coefficient root comparison on all three locally traced
  # segments, same lambda=.7, no time/stability interpretation.
  segments=[range(0,turns[0]),range(turns[0],turns[1]),range(turns[1],len(X))]
  roots=[]
  for k,seg in enumerate(segments):
   i=min(seg,key=lambda i:abs(X[i][-1]-.7));seed=X[i][:-1]
   def fn(v):return ev(np.r_[v,.7])[0]
   def jac(v):return ev(np.r_[v,.7])[1]
   sol=root(fn,seed,jac=jac,tol=2e-11);assert np.max(abs(fn(sol.x)))<1e-8
   E,_=unp(np.r_[sol.x,.7]);roots.append(E)
  pairs=[float(np.sqrt(np.mean(abs(roots[i]-roots[j])**2)))for i in range(3)for j in range(i)]
  assert min(pairs)>.03,(c,pairs)
  for k,E in enumerate(roots):three.append((c,N,k,xx.copy(),E.copy(),min(pairs)))
 print('trace',c,'points',len(X),'turns',len(turns),'final',X[-1][-1])
# Independent continuous ODE shooting at same normalized coefficient=.7
# from refined discrete outgoing-field seeds. No stability interpretation.
last=[r for r in three if r[1]==96];continuum=[]
for c,N,k,xx,E,_ in last:
 eps=float(cells[(c,)][0]['eps']);chi=float(cells[(c,)][0]['chi'])*.7
 def shoot(v,dense=False):
  t=complex(*v)
  def ode(x,y):return [y[1],-(eps+chi*abs(y[0])**2)*y[0]]
  sol=solve_ivp(ode,(xx[-1],0),[t,1j*t],method='DOP853',rtol=2e-12,atol=2e-13,dense_output=dense)
  z=sol.y[1,-1]+1j*sol.y[0,-1]-2j;return np.array([z.real,z.imag]),sol
 t=E[-1];v=root(lambda v:shoot(v)[0],[t.real,t.imag],tol=2e-11).x
 rr,sol=shoot(v,True);assert np.linalg.norm(rr)<1e-9;continuum.append(sol.sol)
with open(out/'reference.csv','w')as f:
 wr=csv.writer(f);wr.writerow(['case','point','independent_residual','tangent_max_difference','tangent_equation_defect','independent_condition','native_condition','condition_relative_difference','arc_defect','independent_corrector_difference']);wr.writerows(stats)
with open(out/'folds.csv','w')as f:
 wr=csv.writer(f);wr.writerow(['case','N','fold','fraction','field_coordinate','unbordered_singular_ratio','residual']);wr.writerows(folds)
with open(out/'three_roots.csv','w')as f:
 wr=csv.writer(f);wr.writerow(['case','N','branch','fraction','transmission','minimum_pairwise_RMS','continuum_RMS'])
 for c,N,k,xx,E,pair in three:
  other=continuum[k](np.clip(xx,0,last[k][3][-1]))[0];e=np.sqrt(np.mean(abs(E-other)**2))
  wr.writerow([c,N,k,.7,abs(E[-1])**2,pair,e])
print('traces',len(points),'accepted points',total,'max independent residual',maxr,'tangent max diff',maxt,'condition rel',maxcond,'arc',maxarc,'corrector max diff',maxroot)
print('fraction derivative centered FD max relative',maxfd)
print('folds',folds)
