import pathlib,csv,sys,collections,itertools,math
import numpy as np
from scipy.linalg import eigh
from scipy.optimize import brentq
from scipy.sparse import coo_matrix
from numpy.polynomial.legendre import leggauss
p=pathlib.Path(sys.argv[1])
def read(n):
 d=collections.defaultdict(list)
 for r in csv.DictReader(open(p/n)):d[int(r['id'])].append(r)
 return d
def val(r,k):return float(r[k])
def arr(rows,k):return np.array([val(r,k) for r in rows])
ss=read('summary.csv');nn=read('nodes.csv');cc=read('cells.csv');hh=read('history.csv')
k0=2*np.pi/1.55e-6;clad=1.45;core=1.72;d=.5e-6;L=3e-6
# finite-window exact even mode, not an infinite-window approximation
def exact(pol):
 ac=1 if pol==0 else 1/core**2;ab=1 if pol==0 else 1/clad**2
 lo=max(clad**2,core**2-(np.pi/(2*k0*d))**2)+1e-12;hi=core**2-1e-12
 def R(n2):
  h=k0*np.sqrt(core**2-n2);q=k0*np.sqrt(n2-clad**2)
  return ac*h*np.tan(h*d)-ab*q/np.tanh(q*(L-d))
 n2=brentq(R,lo,hi,xtol=1e-14);h=k0*np.sqrt(core**2-n2);q=k0*np.sqrt(n2-clad**2)
 def field(y):
  y=np.abs(y)
  return np.where(y<=d,np.cos(h*y),np.cos(h*d)*np.sinh(q*(L-y))/np.sinh(q*(L-d)))
 return np.sqrt(n2),field
results=[];elem_checks=[];cross=[];last={}
g,w=leggauss(8);g=(g+1)/2;w=w/2
Q=np.array([[1-r-(1-r)*s,r,(1-r)*s] for r in g for s in g]);W=np.array([wr*ws*(1-r)*2 for r,wr in zip(g,w) for s,ws in zip(g,w)])
for id,(s,) in ss.items():
 pol=int(s['pol']);method=int(s['method']);level=int(s['level']);nr=nn[id];cr=cc[id];N=len(nr)
 xy=np.column_stack([arr(nr,'x'),arr(nr,'y')])*k0;field=arr(nr,'u');field=field/max(abs(field));fixed=arr(nr,'fixed').astype(bool);assert np.all(field[fixed]==0)
 es=np.array([[int(r[k]) for k in ('a','b','c')] for r in cr]);adj=collections.defaultdict(list)
 A=[];M=[];I=[];J=[];flux=[];eta=[];vmass=0.;volterm=0.;iterm=0.;bterm=0.;area=0.;corearea=0.;f2=0.;u2=0.;fu=0.
 neff,analytic=exact(pol);gap=val(s,'gap')
 for i,(e,r) in enumerate(zip(es,cr)):
  t=xy[e];x=np.c_[np.ones(3),t];G=np.linalg.inv(x)[1:,:].T;ar=abs(np.linalg.det(t[1:]-t[0]))/2
  # independently assemble exact affine P1 consistent mass
  a=1./val(r,'mu') if pol==0 else 1./val(r,'eps')
  m=a*ar/12*(np.ones((3,3))+np.eye(3));K=-a*ar*(G@G.T)+(val(r,'eps')*val(r,'mu')-clad**2)*m
  I.extend(np.repeat(e,3));J.extend(np.tile(e,3));M.extend(m.ravel());A.extend(K.ravel())
  u=field[e];fl=a*u@G;flux.append(fl)
  h=max(np.linalg.norm(t[j]-t[l]) for j,l in itertools.combinations(range(3),2))
  mass=u@m@u;v=h*h*a*(val(r,'eps')*val(r,'mu')-clad**2-gap)**2*mass
  eta.append(v);vmass+=mass;volterm+=v
  for j,l in itertools.combinations(e,2):adj[tuple(sorted((j,l)))].append(i)
  area+=ar
  if val(r,'eps')>clad**2:corearea+=ar
  af=analytic((Q@t)[:,1]/k0);uf=Q@u
  f2+=ar*np.dot(W,af**2);u2+=ar*np.dot(W,uf**2);fu+=ar*np.dot(W,af*uf)
 boundary=0.
 for e,cs in adj.items():
  t=xy[list(e)];dxy=t[1]-t[0]
  if len(cs)==2:
   fl=flux[cs[0]]-flux[cs[1]];j=(fl[0]*dxy[1]-fl[1]*dxy[0])**2
   eta[cs[0]]+=j/2;eta[cs[1]]+=j/2;iterm+=j
  elif len(cs)==1:
   boundary+=np.linalg.norm(dxy)
   # Every singly incident edge must lie on the original rectangle.
   assert np.allclose(abs(t[:,0]),.5e-6*k0,rtol=0,atol=1e-10) or np.allclose(abs(t[:,1]),3e-6*k0,rtol=0,atol=1e-10)
   if not (fixed[e[0]] and fixed[e[1]]):
    fl=flux[cs[0]];j=(fl[0]*dxy[1]-fl[1]*dxy[0])**2;eta[cs[0]]+=j;bterm+=j
  else:raise ValueError('bad edge incidence')
 assert abs(area/(k0*k0)-6e-12)<1e-22 and abs(corearea/(k0*k0)-1e-12)<1e-22
 assert abs(boundary/k0-14e-6)<1e-16
 est=np.sqrt(sum(eta)/vmass);eserr=np.max(abs(np.array(eta)-arr(cr,'indicator_squared')))
 assert abs(est-val(s,'indicator'))<1e-10 and eserr<1e-9
 for x,k in [(volterm,'volume'),(iterm,'interior'),(bterm,'natural'),(vmass,'mass')]:
  assert abs(x-val(s,k))<1e-9
 T=coo_matrix((A,(I,J)),shape=(N,N)).toarray();B=coo_matrix((M,(I,J)),shape=(N,N)).toarray()
 free=~fixed;Tf=T[free][:,free];Bf=B[free][:,free];eigen,vec=eigh(Tf,Bf,subset_by_index=[len(Tf)-1,len(Tf)-1]);xx=field[free]
 ray=(xx@Tf@xx)/(xx@Bf@xx);res=np.linalg.norm(Tf@xx-gap*(Bf@xx))/(np.linalg.norm(Tf@xx)+abs(gap)*np.linalg.norm(Bf@xx))
 assert abs(eigen[0]-gap)<1e-6
 eig_overlap=(xx@Bf@vec[:,0])**2/((xx@Bf@xx)*(vec[:,0]@Bf@vec[:,0]));assert eig_overlap>.999999
 analytic_overlap=fu**2/(f2*u2)
 results.append([id,pol,method,level,N,len(es),val(s,'neff'),neff,abs(val(s,'neff')-neff),abs(eigen[0]-gap),eig_overlap,analytic_overlap,est,eserr,volterm,iterm,bterm,res,abs(ray-gap)])
 for i,v in enumerate(eta):elem_checks.append([id,i,v,abs(v-val(cr[i],'indicator_squared'))])
 old=last.get((pol,method))
 if old is not None:
  oldxy,oldes,oldu=old
  assert np.array_equal(oldxy,xy[:len(oldxy)])
  midpoint={}
  for e in oldes:
   for j,l in itertools.combinations(e,2):
    v=tuple((oldxy[j]+oldxy[l])/2);midpoint[v]=.5*(oldu[j]+oldu[l])
  # long-double std::midpoint in original SI followed by scaling can
  # differ by one ulp from the normalized arithmetic; find nearest exact edge.
  keys=np.array(list(midpoint));values=np.array(list(midpoint.values()))
  pro=np.r_[oldu,[values[np.argmin(np.linalg.norm(keys-t,axis=1))] for t in xy[len(oldxy):]]]
  for t in xy[len(oldxy):]:assert min(np.linalg.norm(keys-t,axis=1))<1e-11
  # Independent geometric mass metric, unlike TM physical weighted mass.
  aa=bb=ab=0.
  for e in es:
   t=xy[e];ar=abs(np.linalg.det(t[1:]-t[0]))/2;m=ar/12*(np.ones((3,3))+np.eye(3))
   aa+=pro[e]@m@pro[e];bb+=field[e]@m@field[e];ab+=pro[e]@m@field[e]
  overlap=ab*ab/(aa*bb)
  if method==0:assert abs(overlap-val(s,'overlap'))<1e-10
  cross.append([id,pol,method,level,overlap,val(s,'overlap') if method==0 else 'nan',len(xy)-len(oldxy)])
 last[pol,method]=(xy,es,field)
for nm,hd,rows in [('oracle-modes.csv',['id','pol','method','level','nodes','cells','native_neff','finite_slab_neff','continuum_index_error','discrete_gap_error','eigen_overlap','analytic_field_overlap','indicator','max_estimator_cell_discrepancy','volume','interior','natural','action_residual','rayleigh_gap_error'],results),('oracle-elements.csv',['id','cell','indicator_squared','error'],elem_checks),('oracle-overlap.csv',['id','pol','method','level','independent_overlap','native_overlap','new_nodes'],cross)]:
 with open(p/nm,'w',newline='') as f:w=csv.writer(f);w.writerow(hd);w.writerows(rows)
print(f'{len(results)} independent eigen/estimator/geometry snapshots, {len(elem_checks)} cell indicators, {len(cross)} nested field-transfer checks')
