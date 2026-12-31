import csv,sys
from pathlib import Path
from collections import defaultdict
import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve
from scipy.integrate import solve_ivp
from scipy.optimize import root
p=Path(sys.argv[1]);out=Path(sys.argv[2]);out.mkdir(exist_ok=True,parents=True)
def read(n):return list(csv.DictReader(open(p/n)))
def group(n):
 d=defaultdict(list)
 for x in read(n):d[int(x['case'])].append(x)
 return d
fields=group('fields.csv');cells=group('cells.csv');stages=group('stages.csv')
q,w=leggauss(5);q=(q+1)/2;w=w/2
basis=np.array([1-q,q]);wave=600e-9
def assemble(x,eps,chi,ni,nt,E,need_jac=True):
 n=len(x);h=np.diff(x);res=np.zeros(n,complex);weight=np.zeros(n)
 u=E[:-1,None]*basis[0]+E[1:,None]*basis[1]
 f=(eps[:,None]+chi[:,None]*abs(u)**2)*u
 for a in range(2):
  ids=np.arange(n-1)+a
  res[ids]+=(1 if a==0 else -1)*(E[:-1]-E[1:])/h-h*(f@(w*basis[a]))
  weight[ids]+=h/2
 res[0]+=-1j*ni*E[0]+2j*ni;res[-1]+=-1j*nt*E[-1]
 weight[0]=max(weight[0],1.);weight[-1]=max(weight[-1],1.)
 norm=np.max(abs(res)/weight)
 if not need_jac:return res,norm
 # Independent Wirtinger linearization: delta(|u|^2 u) =
 # 2|u|^2 delta_u + u^2 conjugate(delta_u).
 C=eps[:,None]+2*chi[:,None]*abs(u)**2
 D=chi[:,None]*u**2
 rows=[];cols=[];vals=[]
 for a in range(2):
  for b in range(2):
   shape=w*basis[a]*basis[b]
   A=(1 if a==b else -1)/h-h*(C@shape)
   B=-h*(D@shape)
   one=A+B;imag=1j*(A-B)
   i=2*(np.arange(n-1)+a);j=2*(np.arange(n-1)+b)
   for di,dj,v in [(0,0,one.real),(0,1,imag.real),(1,0,one.imag),(1,1,imag.imag)]:
    rows.extend(i+di);cols.extend(j+dj);vals.extend(v)
 for i,c in [(0,ni),(2*n-2,nt)]:
  rows.extend([i,i+1]);cols.extend([i+1,i]);vals.extend([c,-c])
 J=coo_matrix((vals,(rows,cols)),shape=(2*n,2*n)).tocsr()
 return res,norm,J
def solve_fe(x,eps,chi,ni,nt):
 E=np.zeros(len(x),complex)
 for frac in np.linspace(0,1,5):
  for k in range(30):
   r,n,J=assemble(x,eps,frac*chi,ni,nt,E)
   if n<2e-11*(1+np.max(abs(E))):break
   rhs=-np.stack((r.real,r.imag),axis=1).ravel();step=spsolve(J,rhs).reshape(-1,2);step=step[:,0]+1j*step[:,1]
   alpha=1
   for _ in range(25):
    trial=E+alpha*step;v,pn=assemble(x,eps,frac*chi,ni,nt,trial,False)
    if pn<n:E=trial;break
    alpha*=.5
   else:raise RuntimeError('independent FE line search')
  else:raise RuntimeError('independent FE iteration cap')
 return E
def continuum(family,scale,ni,nt,L):
 if family==0:materials=[(0,L,2.25-.25*scale,.25*scale)]
 elif family==1:materials=[(0,L,2.,.8*scale)]
 elif family==2:materials=[(0,L/2,1.6,.15*scale),(L/2,L,2.2,.45*scale)]
 else:materials=[(0,L,1.4,.2*scale)]
 mats=[(2*np.pi*a,2*np.pi*b,e,c)for a,b,e,c in materials]
 def shoot(t,frac,keep=False):
  Y=np.array([t,1j*nt*t]);parts=[]
  for a,b,eps,chi in mats[::-1]:
   def ode(x,y):return np.array([y[1],-(eps+frac*chi*abs(y[0])**2)*y[0]])
   r=solve_ivp(ode,(b,a),Y,method='DOP853',rtol=2e-12,atol=2e-13,max_step=.08,dense_output=keep)
   assert r.success
   Y=r.y[:,-1]
   if keep:parts.append((a,b,r.sol))
  return Y[1]+1j*ni*Y[0],parts
 t=2j*ni/shoot(1.,0)[0]
 for frac in np.linspace(0,1,5)[1:]:
  def f(v):
   y,_=shoot(v[0]+1j*v[1],frac)
   z=y-2j*ni
   return [z.real,z.imag]
  opt=root(f,[t.real,t.imag],tol=1e-10)
  assert np.linalg.norm(f(opt.x))<1e-10,(family,scale,opt.message)
  t=complex(*opt.x)
 val,parts=shoot(t,1,True)
 assert abs(val-2j*ni)<1e-10
 def evaluate(x):
  x=np.array(x);v=np.zeros(len(x),complex)
  for a,b,sol in parts:
   mask=(x>=a-1e-12)&(x<=b+1e-12)
   v[mask]=sol(np.clip(x[mask],a,b))[0]
  return v
 return evaluate
rng=np.random.default_rng(581)
maxfield=maxres=maxpower=maxfd=maxanalytic=0.;continuum_cache={};compare=[]
with open(out/'reference.csv','w')as f:
 wr=csv.writer(f);wr.writerow(['case','family','scale','n','variant','fraction','native_status','field_vs_independent_FE_max','native_residual_independent','power_R_delta','power_T_delta','continuum_R','native_continuum_E_max','native_continuum_E_RMS','native_continuum_R_abs','continuum_analytic_uniform'])
 for r in read('summary.csv'):
  i=int(r['case']);family=int(r['family']);scale=float(r['scale']);n=int(r['n']);variant=int(r['variant']);frac=float(r['fraction']);ni=float(r['ni']);nt=float(r['nt']);L=float(r['L'])
  rr=fields[i];x=np.array([float(a['x_m'])*2*np.pi/wave for a in rr])
  E=np.array([complex(float(a['real']),float(a['imag']))for a in rr])
  ee=np.array([float(a['eps'])for a in cells[i]]);cc=np.array([float(a['kerr'])for a in cells[i]])*frac
  ref=solve_fe(x,ee,cc,ni,nt)
  er=np.max(abs(E-ref));res,norm,J=assemble(x,ee,cc,ni,nt,E)
  R=abs(ref[0]-1)**2;T=nt/ni*abs(ref[-1])**2
  dr=abs(R-float(r['R']));dt=abs(T-float(r['T']))
  assert er<2e-8 and norm<5e-9 and max(dr,dt)<2e-8,(i,er,norm,dr,dt)
  # Directional finite difference check independent from the native Newton
  # Jacobian; compare the independently assembled analytical sparse operator.
  for _ in range(4):
   v=rng.standard_normal(2*len(x));v/=np.linalg.norm(v);z=v.reshape(-1,2);z=z[:,0]+1j*z[:,1]
   ra=assemble(x,ee,cc,ni,nt,E+1e-5*z,False)[0];rb=assemble(x,ee,cc,ni,nt,E-1e-5*z,False)[0]
   fd=np.stack(((ra-rb).real,(ra-rb).imag),axis=1).ravel()/2e-5
   d=np.max(abs(fd-J@v))/max(1,np.max(abs(J@v)))
   assert d<1e-8;maxfd=max(maxfd,d)
  a=b=c=d=''
  if variant==0:
   key=(family,scale)
   if key not in continuum_cache:continuum_cache[key]=continuum(family,scale,ni,nt,L)
   exact=continuum_cache[key](x)
   a=abs(exact[0]-1)**2;b=np.max(abs(E-exact));c=np.sqrt(np.mean(abs(E-exact)**2));d=abs(float(r['R'])-a)
   if family==0:
    expected=np.exp(1j*1.5*x);an=np.max(abs(exact-expected));maxanalytic=max(maxanalytic,an);assert an<1e-10
   else:an=''
  else:an=''
  # Each accepted stage must decrease its residual; a failed trial must
  # not replace the last accepted coefficient fraction.
  accepted=0.
  for st in stages[i]:
   if int(st['status'])==0:
    assert float(st['final_residual'])<=float(st['initial_residual'])+1e-14
    assert float(st['fraction'])>accepted
    accepted=float(st['fraction'])
  if stages[i]:assert accepted==frac
  if variant==0 or variant==4:assert int(r['native_status'])==0 if 'native_status' in r else int(r['status'])==0
  wr.writerow([i,family,scale,n,variant,frac,r['status'],er,norm,dr,dt,a,b,c,d,an])
  maxfield=max(maxfield,er);maxres=max(maxres,norm);maxpower=max(maxpower,dr,dt)
  compare.append((i,family,scale,n,b,c))
print('independent FE cases',len(compare),'max field',maxfield,'max residual',maxres,'power difference',maxpower,'directional Jacobian error',maxfd,'continuum uniform analytic',maxanalytic)
for family in range(4):
 for scale in [0.,.5,1.]:
  r=[x for x in compare if x[1]==family and x[2]==scale and x[4]!='']
  ratio=r[0][5]/r[-1][5]
  assert ratio>25,(family,scale,ratio)
  print('continuum mesh family',family,'scale',scale,'RMS',r[0][5],r[-1][5],'factor',ratio)
