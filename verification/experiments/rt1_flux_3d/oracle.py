import sys, numpy as np, pandas as pd
from pathlib import Path
import itertools, math
p=Path(sys.argv[1]);out=Path(sys.argv[2]);out.mkdir(exist_ok=True,parents=True)
S=pd.read_csv(p/'summary.csv');N=pd.read_csv(p/'nodes.csv');C=pd.read_csv(p/'cells.csv');F=pd.read_csv(p/'faces.csv');P=pd.read_csv(p/'samples.csv')
M3=np.zeros((3,3,3))
for i,j,l in itertools.product(range(3),repeat=3):
 M3[i,j,l]=2*math.prod(math.factorial([i,j,l].count(k))for k in range(3))/math.factorial(5)
M2=(np.eye(3)+np.ones((3,3)))/12
rows=[]
for r in S.itertuples(index=False):
 c=r.case;k=r.k;n=r.n
 x=N[N.case==c][['x','y','z']].to_numpy();ids=C[C.case==c][['n0','n1','n2','n3']].to_numpy()
 f=F[F.case==c];fn=f[['n0','n1','n2']].to_numpy();norm=f[['nx','ny','nz']].to_numpy();area=f.area.to_numpy();tr=f[['t0','t1','t2']].to_numpy();fv=x[fn]
 # Exact face normal projection of quadratic polynomial from simplex moments.
 exact_mom=k*np.einsum('fjd,fld,fd,ijl->fi',fv,fv,norm,M3)
 ref=exact_mom@np.linalg.inv(M2)
 face_err=np.max(np.abs(ref-tr));assert face_err<2e-12*max(1,k)
 # Independent geometry orientation, normal magnitude and surface area.
 cross=np.cross(fv[:,1]-fv[:,0],fv[:,2]-fv[:,0]);nlen=np.linalg.norm(cross,axis=1)
 assert np.max(np.abs(nlen/2-area))<1e-14
 assert np.max(np.abs(np.abs(np.einsum('ij,ij->i',cross,norm))/nlen-1))<2e-14
 xv=x[ids];vol=np.abs(np.linalg.det(xv[:,1:]-xv[:,:1]))/6
 cnt=len(ids);A=np.empty((cnt,12,12));rhs=np.empty((cnt,12));idx=np.zeros(cnt,dtype=int);powers=np.zeros(cnt)
 # q(z) = affine(z) + z * (constant gradient f dot z) /4, z normalized by local h=1/n.
 h=1/n
 powers[:]=0
 for fi,g in enumerate(f.itertuples(index=False)):
  for ci,sign in ((g.first,1),(g.second,-1)):
   if ci<0:continue
   no=norm[fi]*sign;z=(fv[fi]-xv[ci,0])/h;powers[ci]+=area[fi]*np.mean(tr[fi])*sign
   for j in range(3):
    row=idx[ci];idx[ci]+=1;u=z[j];A[ci,row,:]=(no[:,None]*np.r_[1,u][None,:]).reshape(12)
    known=u*(2*k*h*h*np.sum(u)/4);rhs[ci,row]=tr[fi,j]*sign-no@known
 assert (idx==12).all()
 # Independent direct polynomial solve, no vertex-normal reconstruction.
 coef=np.linalg.solve(A,rhs[...,None])[...,0].reshape(cnt,3,4)
 ps=P[P.case==c];cell=ps.cell.to_numpy();b=ps[['b0','b1','b2','b3']].to_numpy();xp=ps[['x','y','z']].to_numpy();native=ps[['qx','qy','qz']].to_numpy();truth=k*xp*xp;z=(xp-xv[cell,0])/h;known=z*(2*k*h*h*np.sum(z,axis=1)[:,None]/4)
 refq=np.einsum('nij,nj->ni',coef[cell],np.c_[np.ones(len(z)),z])+known
 qerr=np.max(np.abs(refq-native));derr=np.max(np.abs(ps['div'].to_numpy()-2*k*np.sum(xp,axis=1)));bal=np.max(np.abs(powers-vol*2*k*np.mean(xv.sum(axis=2),axis=1)))
 assert qerr<2e-11*max(1,k) and derr<2e-10*max(1,k) and bal<2e-12*max(1,k)
 w=ps['w'].to_numpy();rt0=ps[['rt0x','rt0y','rt0z']].to_numpy();e1=np.sqrt(np.sum(w*np.sum((native-truth)**2,axis=1)));e0=np.sqrt(np.sum(w*np.sum((rt0-truth)**2,axis=1)))
 assert abs(e1-r.rt1_l2)<2e-12 and abs(e0-r.rt0_l2)<2e-12
 rows.append([c,n,k,cnt,len(f),len(ps),face_err,qerr,derr,bal,e1,e0,e0/e1])
outframe=pd.DataFrame(rows,columns=['case','n','k','cells','faces','samples','projection_max_error','direct_rt1_max_error','divergence_max_error','balance_max_error','rt1_l2','rt0_l2','rt0_over_rt1'])
outframe.to_csv(out/'reference.csv',index=False)
for k,g in outframe.groupby('k'):
 ratio=g.rt1_l2.to_numpy()[:-1]/g.rt1_l2.to_numpy()[1:]
 order=np.log(ratio)/np.log(g.n.to_numpy()[1:]/g.n.to_numpy()[:-1])
 assert np.all(order>1.95) and np.all(order<2.05)
 print('k',k,'RT1 order',order,'RT0 orders',np.log(g.rt0_l2.to_numpy()[:-1]/g.rt0_l2.to_numpy()[1:])/np.log(g.n.to_numpy()[1:]/g.n.to_numpy()[:-1]),'finest improvement',g.rt0_over_rt1.iloc[-1])
print('actual cells',outframe.cells.sum(),'faces',outframe.faces.sum(),'point checks',outframe.samples.sum(),'maxima',outframe[['projection_max_error','direct_rt1_max_error','divergence_max_error','balance_max_error']].max().to_dict())
