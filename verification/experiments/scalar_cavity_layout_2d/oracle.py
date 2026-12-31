"""Independent dense generalized FEM reference on small declared scalar meshes."""
import csv,sys,pathlib,collections
import numpy as np
from scipy.linalg import eigh
d=pathlib.Path(sys.argv[1])
def group(f):
 out=collections.defaultdict(list)
 for r in csv.DictReader(open(d/f)):out[r['id']].append(r)
 return out
def fl(rows,keys):return np.array([[float(r[k]) for k in keys] for r in rows])
def it(rows,keys):return np.array([[int(r[k]) for k in keys] for r in rows])
ns=group('nodes.csv');cs=group('cells.csv');ts=group('trials.csv');ds=group('designs.csv');ss=group('summary.csv');gs=group('gradient.csv');fs=group('fd.csv');hs=group('holdout.csv')
def assemble(x,t,g,count):
 N=len(x);L=max(np.ptp(x,axis=0));p=x[t]/L
 edge=collections.Counter(tuple(sorted([a[j],a[(j+1)%3]])) for a in t for j in range(3))
 bd=set(i for e,v in edge.items() if v==1 for i in e);free=np.array([i for i in range(N) if i not in bd])
 fullK=np.zeros((N,N));fullM=np.zeros((count,N,N));areas=[]
 for e,a in enumerate(t):
  D=np.column_stack([np.ones(3),p[e]]);area=abs(np.linalg.det(D))/2;areas.append(area)
  grad=np.linalg.inv(D)[1:,:];idx=np.ix_(a,a)
  fullK[idx]+=area*(grad.T@grad);fullM[g[e]][idx]+=area*(np.ones((3,3))+np.eye(3))/12
 K=fullK[np.ix_(free,free)];Ms=fullM[:,free][:,:,free];area=np.array(areas)
 weights=np.bincount(g,area,count)/area.sum()
 return K,Ms,free,weights
def eigen(K,Ms,rho,target=None):
 M=np.einsum('i,ijk->jk',1+3*rho,Ms);values,v=eigh(K,M,subset_by_index=[0,1])
 lam=values[0];u=v[:,0];grad=-lam*3*np.einsum('i,kij,j->k',u,Ms,u)
 obj=lam
 if target is not None:
  err=lam/target-1;obj=.5*err**2;grad=grad*err/target
 return lam,obj,grad,(values[1]-lam)/lam,u,M
def make(nx,ny):
 x=np.array([(i*1.2e-6/nx,j*.8e-6/ny) for j in range(ny+1) for i in range(nx+1)])
 t=[]
 for j in range(ny):
  for i in range(nx):
   a=j*(nx+1)+i;b=a+1;c=a+nx+1;e=c+1;t.extend([(a,b,e),(a,e,c)])
 return x,np.array(t)
out=[];trialout=[];fdout=[];exhaustive=[]
for id,nr in ns.items():
 summary=ss[id][0];nx=int(summary['nx']);ny=int(summary['ny']);mode=int(summary['mode']);count=int(summary['groups'])
 target=float(summary['target']) if mode==1 else None
 x=fl(nr,['x','y']);t=it(cs[id],'abc');g=it(cs[id],['group']).ravel()
 K,Ms,free,w=assemble(x,t,g,count)
 gr=gs[id];weights,rho,native_grad=fl(gr,['weight','density','gradient']).T;assert np.max(abs(w-weights))<1e-12
 designs=collections.defaultdict(list)
 for r in ds[id]:designs[int(r['trial'])].append(r)
 old=float('inf')
 for r in ts[id]:
  z=col=np.array([float(o['density']) for o in designs[int(r['trial'])]])
  assert max(z)<=1 and min(z)>=0 and abs(w@z-.4)<1e-12
  lam,J,_,gap,_,_=eigen(K,Ms,z,target)
  er=abs(lam-float(r['lambda']));ej=abs(J-float(r['J']))
  assert er<2e-7 and ej<2e-7,(id,r['trial'],er,ej)
  if r['accepted']=='1':
   assert float(r['J'])<old and r['gap_rejected']=='0';old=float(r['J'])
  trialout.append(dict(id=id,trial=r['trial'],accepted=r['accepted'],lambda_error=er,objective_error=ej,volume_error=abs(w@z-.4),gap_error=abs(gap-float(r['gap']))))
 lam,J,gradient,gap,u,M=eigen(K,Ms,rho,target);field=fl(nr,['field']).ravel()
 grad_error=max(abs(gradient-native_grad));assert grad_error<1e-6,(id,grad_error)
 # Eigenvectors may differ by sign. Compare original-pencil residual and mass norm.
 un=field[free];res=np.linalg.norm(K@un-lam*(M@un))/(np.linalg.norm(K@un)+lam*np.linalg.norm(M@un))
 assert res<1e-8 and abs(un@M@un-1)<1e-9 and abs(abs(un@M@u)-1)<1e-7
 for r in fs[id]:
  i,j=int(r['group0']),int(r['group1']);h=float(r['h']);direction=np.zeros(count);direction[i]=float(r['d0']);direction[j]=float(r['d1'])
  init=np.array([float(o["density"]) for o in designs[0]]);g0=eigen(K,Ms,init,target)[2]
  expected=g0@direction;fd=(eigen(K,Ms,init+h*direction,target)[1]-eigen(K,Ms,init-h*direction,target)[1])/(2*h)
  native=float(r['adjoint']);nativefd=float(r['central'])
  assert abs(expected-native)<1e-6 and abs(fd-nativefd)<1e-6 and abs(fd-native)<2e-6
  fdout.append(dict(id=id,group=j,independent_derivative=expected,independent_fd=fd,native_derivative=native,native_fd=nativefd,error=abs(expected-native),fd_error=abs(fd-native)))
 # Independent mesh-to-mesh map by normalized coarse rectangle and diagonal.
 xf,tf=make(nx*2,ny*2);c=xf[tf].mean(axis=1);cx=c[:,0]*nx/(1.2e-6);cy=c[:,1]*ny/(.8e-6);i=np.floor(cx).astype(int);j=np.floor(cy).astype(int)
 coarsetri=2*(j*nx+i)+(cy-j>cx-i).astype(int);gf=g[coarsetri]
 KF,MF,_,wf=assemble(xf,tf,gf,count)
 f0=eigen(KF,MF,np.full(count,.4))[0];f1=eigen(KF,MF,rho)[0]
 hr=hs[id][0];herr=max(abs(f0-float(hr['lambda_uniform'])),abs(f1-float(hr['lambda_layout'])))
 assert herr<2e-7 and abs(wf@rho-.4)<1e-12,(id,herr,wf@rho)
 gridbest=float('nan');gridgap=float('nan')
 if id=='6_0':
  assert count==3 and max(abs(w-1/3))<1e-12
  for i in range(11):
   for j in range(11):
    k=12-i-j
    if 0<=k<=10:
     z=np.array([i,j,k])/10;ev=eigen(K,Ms,z)[0];exhaustive.append(dict(id=id,d0=z[0],d1=z[1],d2=z[2],lambda_value=ev))
  gridbest=min(r['lambda_value'] for r in exhaustive);gridgap=lam-gridbest
 elif id=='6_3':
  gridbest=min(r['lambda_value'] for r in exhaustive);gridgap=lam-gridbest
 out.append(dict(id=id,lambda_final=lam,objective=J,gradient_error=grad_error,original_residual=res,holdout_uniform=f0,holdout_layout=f1,holdout_reference_error=herr,holdout_area=wf@rho,coarse_grid_best=gridbest,continuous_minus_grid=gridgap))
for f,rows in [('oracle.csv',out),('trial_oracle.csv',trialout),('fd_oracle.csv',fdout),('exhaustive.csv',exhaustive)]:
 with open(d/f,'w') as o:
  w=csv.DictWriter(o,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
print(f'5 independent local layouts, {len(trialout)} trial eigen/objective/area checks, {len(fdout)} feasible derivative probes, 5 finer mesh checks, {len(exhaustive)} coarse exhaustive grid designs')
