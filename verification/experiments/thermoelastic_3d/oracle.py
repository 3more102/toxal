"""Independent affine tetrahedron FEM and layered continuum 1D reference."""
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
ns=group('nodes.csv');cs=group('cells.csv');ss=group('summary.csv')
out=[]
for id,nrows in ns.items():
 n,mode=map(int,id.split('_'));x=fl(nrows,'xyz');T=fl(nrows,['T']).ravel();u=fl(nrows,['ux','uy','uz']);r=fl(nrows,['rx','ry','rz'])
 ct=cs[id];t=it(ct,'abcd');k,q,E,nu,alpha,ref,dt=fl(ct,['k','q','E','nu','alpha','reference','dT']).T
 stress=fl(ct,['sxx','syy','szz','sxy','syz','sxz']);N=len(x);p=x[t]
 vol=abs(np.linalg.det(p[:,1:]-p[:,:1]))/6
 grad=np.linalg.inv(np.concatenate([np.ones((len(t),4,1)),p],axis=2))[:,1:,:].transpose(0,2,1)
 row=np.repeat(t,4,axis=1).ravel();col=np.tile(t,(1,4)).ravel()
 Ke=vol[:,None,None]*np.einsum('tik,tjk->tij',grad,grad)
 K=coo_matrix(((Ke*k[:,None,None]).ravel(),(row,col)),shape=(N,N)).tocsr()
 b=np.bincount(t.ravel(),np.repeat(vol*q/4,4),N)
 left=x[:,0]==0;right=x[:,0]==.02;fixed=left|right;free=~fixed
 z=np.zeros(N);z[left]=310 if mode==0 else 300;z[right]=310 if mode==0 else 340
 z[free]=spsolve(K[free][:,free],b[free]-K[free][:,fixed]@z[fixed])
 dt0=z[t].mean(axis=1)-ref
 lam=E*nu/((1+nu)*(1-2*nu));mu=E/(2*(1+nu))
 # Independent engineering Voigt shear formulation.
 D=np.zeros((len(t),6,6));D[:,:3,:3]=lam[:,None,None]
 for j in range(3):D[:,j,j]+=2*mu;D[:,j+3,j+3]=mu
 B=np.zeros((len(t),6,12))
 for j in range(4):
  gx,gy,gz=grad[:,j,:].T
  B[:,0,3*j]=gx;B[:,1,3*j+1]=gy;B[:,2,3*j+2]=gz
  B[:,3,3*j]=gy;B[:,3,3*j+1]=gx
  B[:,4,3*j+1]=gz;B[:,4,3*j+2]=gy
  B[:,5,3*j]=gz;B[:,5,3*j+2]=gx
 eth=np.zeros((len(t),6));eth[:,:3]=(alpha*dt0)[:,None]
 em=np.einsum('tki,tkl,tlj->tij',B,D,B)*vol[:,None,None]
 load=np.einsum('tki,tkl,tl->ti',B,D,eth)*vol[:,None]
 dof=(3*t[:,:,None]+np.arange(3)).reshape(-1,12)
 A=coo_matrix((em.ravel(),(np.repeat(dof,12,axis=1).ravel(),np.tile(dof,(1,12)).ravel())),shape=(3*N,3*N)).tocsr()
 rhs=np.bincount(dof.ravel(),load.ravel(),3*N);mfree=np.zeros((N,3),bool);mfree[:,0]=~(left|(right if mode==2 else False));mfree=mfree.ravel()
 v=np.zeros(3*N);v[mfree]=spsolve(A[mfree][:,mfree],rhs[mfree])
 eps=np.einsum('tij,tj->ti',B,v[dof])-eth
 sig=np.einsum('tij,tj->ti',D,eps)
 reac=(A@v-rhs).reshape(-1,3)
 energy=.5*np.sum(vol*np.einsum('ti,ti->t',sig,eps))
 # independently analytic continuum: 1D two layers, exact heat flux continuity.
 H=.02;a=.01;source=500000 if mode==2 else 0
 kl=2;kr=2 if mode==0 else 6;Tl=310 if mode==0 else 300;Tr=310 if mode==0 else 340
 integral1=a/kl+(H-a)/kr;integralx=a*a/(2*kl)+(H*H-a*a)/(2*kr)
 # q(x)=flux0+source*x, T'=-q(x)/k
 flux0=(Tl-Tr-source*integralx)/integral1
 def temp(x):
  ab=min(x,a)
  return Tl-(flux0*ab+source*ab*ab/2)/kl-(flux0*(x-ab)+source*(x*x-ab*ab)/2)/kr
 def props(x):
  right=mode!=0 and x>a
  return (4e9,.3,2e-5,305) if right else (2e9,.25,1e-5,300)
 def strainfree(x):
  e,nu,al,rr=props(x);return (1+nu)/(1-nu)*al*(temp(x)-rr)
 def compli(x):
  e,nu,al,rr=props(x);return (1+nu)*(1-2*nu)/(e*(1-nu))
 integ=lambda f,z:quad(f,0,z,points=[a] if z>a else None,epsabs=1e-15)[0] if z>0 else 0.
 axial=-integ(strainfree,H)/integ(compli,H) if mode==2 else 0
 ux=np.array([integ(strainfree,xx)+axial*integ(compli,xx) for xx in x[:,0]])
 te=np.array([temp(xx) for xx in x[:,0]])
 sums=ss[id][0]
 erT=max(abs(T-z));erdt=max(abs(dt-dt0));eru=np.max(abs(v.reshape(-1,3)-u));ers=np.max(abs(sig-stress));err=np.max(abs(reac-r))
 heat=b.sum();hout=-(K@z-b)[fixed].sum()
 assert max(erT,erdt)<1e-7 and eru<1e-10 and ers<.1 and err<1e-5,(id,erT,erdt,eru,ers,err)
 assert abs(energy-float(sums['energy']))<1e-9 and abs(heat-float(sums['heat']))<1e-9 and abs(hout-float(sums['dirichlet_out']))<1e-8
 assert np.max(abs(r.sum(axis=0)))<1e-6
 out.append(dict(id=id,n=n,mode=mode,independent_T_max=erT,independent_dt_max=erdt,independent_u_max=eru,independent_stress_max=ers,independent_reaction_max=err,independent_energy=energy,continuum_T_rms=np.sqrt(np.mean((T-te)**2)),continuum_u_rms=np.sqrt(np.mean((u[:,0]-ux)**2)),continuum_tip=integ(strainfree,H)+axial*integ(compli,H),native_tip=u[right,0].mean(),continuum_axial_stress=axial,native_axial_mean=np.average(stress[:,0],weights=vol),balance_defect=float(sums['balance']),free_heat=float(sums['free_heat']),net_reaction=np.max(abs(r.sum(axis=0)))))
for mode in [1,2]:
 rows=[r for r in out if r['mode']==mode]
 assert rows[0]['continuum_u_rms']>rows[-1]['continuum_u_rms'],rows
with open(d/'oracle.csv','w') as f:
 w=csv.DictWriter(f,fieldnames=list(out[0]));w.writeheader();w.writerows(out)
print("Independent thermal and elastic sparse direct systems, energy, reactions, exact layered continuum: 9/9")
