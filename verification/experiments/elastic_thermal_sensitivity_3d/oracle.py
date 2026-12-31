"""Independent sparse affine P1 reference; no native adjoint or matrix access."""
import csv,sys,pathlib,collections
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve
from scipy.integrate import quad
d=pathlib.Path(sys.argv[1])
def group(file):
 out=collections.defaultdict(list)
 for r in csv.DictReader(open(d/file)):out[r['id']].append(r)
 return out
def fl(rows,keys):return np.array([[float(r[k]) for k in keys] for r in rows])
def it(rows,keys):return np.array([[int(r[k]) for k in keys] for r in rows])
ns=group('nodes.csv');cs=group('cells.csv');ss=group('summary.csv');fs=group('fd.csv')
out=[];fout=[]
for id,nrows in ns.items():
 n,mode=map(int,id.split('_'));x=fl(nrows,'xyz');u=fl(nrows,['ux','uy','uz']).ravel();adj=fl(nrows,['lx','ly','lz']).ravel();w=fl(nrows,['wx','wy','wz']).ravel()
 fixed=it(nrows,['fixx','fixy','fixz']).ravel().astype(bool);free=~fixed
 prescribed=fl(nrows,['px','py','pz']).ravel();prescribed[free]=0
 ct=cs[id];t=it(ct,'abcd');E,nu,alpha,dt,da,dT=fl(ct,['E','nu','alpha','dt','da','dT']).T
 N=len(x);p=x[t];vol=abs(np.linalg.det(p[:,1:]-p[:,:1]))/6
 grad=np.linalg.inv(np.concatenate([np.ones((len(t),4,1)),p],axis=2))[:,1:,:].transpose(0,2,1)
 la=E*nu/((1+nu)*(1-2*nu));mu=E/(2*(1+nu))
 D=np.zeros((len(t),6,6));D[:,:3,:3]=la[:,None,None]
 for j in range(3):D[:,j,j]+=2*mu;D[:,j+3,j+3]=mu
 B=np.zeros((len(t),6,12))
 for j in range(4):
  gx,gy,gz=grad[:,j,:].T
  B[:,0,3*j]=gx;B[:,1,3*j+1]=gy;B[:,2,3*j+2]=gz
  B[:,3,3*j]=gy;B[:,3,3*j+1]=gx;B[:,4,3*j+1]=gz;B[:,4,3*j+2]=gy;B[:,5,3*j]=gz;B[:,5,3*j+2]=gx
 em=np.einsum('tki,tkl,tlj->tij',B,D,B)*vol[:,None,None]
 eth=np.zeros((len(t),6));eth[:,:3]=1
 load=np.einsum('tki,tkl,tl->ti',B,D,eth)*vol[:,None]
 dof=(3*t[:,:,None]+np.arange(3)).reshape(-1,12)
 A=coo_matrix((em.ravel(),(np.repeat(dof,12,axis=1).ravel(),np.tile(dof,(1,12)).ravel())),shape=(3*N,3*N)).tocsr()
 rhs=np.bincount(dof.ravel(),(load*(alpha*dt)[:,None]).ravel(),3*N)
 K=A[free][:,free];v=prescribed.copy();v[free]=spsolve(K,rhs[free]-A[free][:,fixed]@v[fixed])
 z=np.zeros(3*N);z[free]=spsolve(K,w[free])
 # Explicit contraction of exact derivative of FE assembled thermal load.
 common=np.sum(load*z[dof],axis=1);ga=common*dt;gt=common*alpha
 err_u=max(abs(u-v));err_l=max(abs(adj-z));err_da=max(abs(da-ga));err_dT=max(abs(dT-gt));J=w@v
 assert max(err_u,err_l,err_da,err_dT)<1e-8,(id,err_u,err_l,err_da,err_dT)
 assert abs(J-float(ss[id][0]['J']))<1e-9
 for r in fs[id]:
  e=int(r['cell']);param=int(r['param']);h=float(r['step']);expected=ga[e] if param else gt[e];coef=dt[e] if param else alpha[e]
  db=np.bincount(dof[e],load[e]*coef,3*N)
  plus=v.copy();minus=v.copy()
  plus[free]=spsolve(K,rhs[free]+h*db[free]-A[free][:,fixed]@v[fixed])
  minus[free]=spsolve(K,rhs[free]-h*db[free]-A[free][:,fixed]@v[fixed])
  independently=(w@plus-w@minus)/(2*h);native=float(r['derivative'])
  assert abs(native-expected)<1e-7 and abs(independently-expected)<1e-7
  fout.append(dict(id=id,cell=e,param=param,native=native,independent=independently,analytic=expected,native_error=abs(native-expected),independent_error=abs(independently-expected)))
 # 1D exact axial continuum under all transverse displacement restraints.
 if mode==0:exactJ=5./3*.002*5;exact_dT=5./3*.002;exact_da=5./3*5
 elif mode==1:
  exactJ=quad(lambda s:(5./3 if s<.5 else 1.3/.7)*(.002 if s<.5 else -.001)*(2+6*s),0,1,points=[.5])[0]
  exact_dT=5./3*.002*.5+1.3/.7*(-.001)*.5
  exact_da=quad(lambda s:(5./3 if s<.5 else 1.3/.7)*(2+6*s),0,1,points=[.5])[0]
 else:exactJ=exact_dT=exact_da=float('nan')
 out.append(dict(id=id,n=n,mode=mode,J=J,exact_J=exactJ,dT_sum=gt.sum(),exact_dT=exact_dT,da_sum=ga.sum(),exact_da=exact_da,max_forward_error=err_u,max_adjoint_error=err_l,max_da_error=err_da,max_dT_error=err_dT))
for r in out:
 if r['mode']==0:assert max(abs(r['J']-r['exact_J']),abs(r['dT_sum']-r['exact_dT']),abs(r['da_sum']-r['exact_da']))<1e-10
rows=[r for r in out if r['mode']==1]
assert abs(rows[-1]['J']-rows[-1]['exact_J'])<abs(rows[0]['J']-rows[0]['exact_J'])
for file,rows in [('oracle.csv',out),('fd_oracle.csv',fout)]:
 with open(d/file,'w') as f:
  writer=csv.DictWriter(f,fieldnames=list(rows[0]));writer.writeheader();writer.writerows(rows)
print(f'SciPy independent primal and adjoint: {len(out)} cases; independent finite differences: {len(fout)}')
