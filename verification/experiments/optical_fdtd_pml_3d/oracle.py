import csv,sys
from pathlib import Path
from collections import defaultdict
import numpy as np
p=Path(sys.argv[1]);out=Path(sys.argv[2]);out.mkdir(exist_ok=True,parents=True)
def read(n):return list(csv.DictReader(open(p/n)))
def kernel(q,s,eps,thick,rates,steps,order=3):
 # Shape (2,3,2,z,y,x), physical axis a maps to array axis 2-a.
 q=q.copy();shape=q.shape[-3:][::-1];coef=[]
 for group in range(2):
  ax=[]
  for a,N in enumerate(shape):
   x=np.arange(N)+(group*.5);t=thick[a]
   f=np.maximum(0,np.maximum((t-x)/max(t,1),(x-(N-t))/max(t,1))) if t else np.zeros(N)
   k=rates[a]*f**order/2
   dims=[1,1,1];dims[2-a]=N
   ax.append(((1-k).reshape(dims)/(1+k).reshape(dims),(s[a]/(1+k)/(eps if group==0 else 1)).reshape(dims)))
  coef.append(ax)
 peak=np.max(abs(q))
 for _ in range(steps):
  E=q[0].sum(axis=1)
  for a in range(3):
   b=(a+1)%3;c=(a+2)%3;Ab,Bb=coef[1][b];Ac,Bc=coef[1][c]
   q[1,a,0]=Ab*q[1,a,0]-Bb*(np.roll(E[c],-1,axis=2-b)-E[c])
   q[1,a,1]=Ac*q[1,a,1]+Bc*(np.roll(E[b],-1,axis=2-c)-E[b])
  H=q[1].sum(axis=1)
  for a in range(3):
   b=(a+1)%3;c=(a+2)%3;Ab,Bb=coef[0][b];Ac,Bc=coef[0][c]
   q[0,a,0]=Ab*q[0,a,0]+Bb*(H[c]-np.roll(H[c],1,axis=2-b))
   q[0,a,1]=Ac*q[0,a,1]-Bc*(H[b]-np.roll(H[b],1,axis=2-c))
  peak=max(peak,np.max(abs(q)))
 return q,peak
def energy(q,eps,dx,thick=(0,0,0)):
 T=q.sum(axis=2);nx,ny,nz=T.shape[-3:][::-1];a,b,c=thick
 T=T[:,:,c:nz-c if c else nz,b:ny-b if b else ny,a:nx-a if a else nx]
 return np.prod(dx)*.5*(eps*np.sum(T[0]**2)+np.sum(T[1]**2))
def modes(theta,s,eps,pol,weights):
 kap=s*np.sin(theta/2);mag=np.linalg.norm(kap,axis=1);d=kap/mag[:,None];sw=mag/np.sqrt(eps);w=2*np.arcsin(sw)
 e=pol-d*(d@pol)[:,None];e/=np.linalg.norm(e,axis=1)[:,None];h=np.sqrt(eps)*np.cross(d,e)
 spl=np.zeros((2,3,2,len(w)))
 for a in range(3):
  b=(a+1)%3;c=(a+2)%3
  spl[0,a,0]=-kap[:,b]*h[:,c]/(eps*sw)
  spl[0,a,1]=kap[:,c]*h[:,b]/(eps*sw)
  spl[1,a,0]=kap[:,b]*e[:,c]/sw
  spl[1,a,1]=-kap[:,c]*e[:,b]/sw
 return w,spl*weights[None,None,None,:]/sum(weights)
def field(shape,theta,w,spl,center,time):
 nx,ny,nz=shape;z,y,x=np.indices((nz,ny,nx));xyz=np.stack((x,y,z),axis=-1).reshape(-1,3)-center
 phase=xyz@theta.T
 out=np.empty((2,3,2,nz,ny,nx))
 for g in range(2):
  for a in range(3):
   off=theta[:,a]/2 if g==0 else (theta.sum(axis=1)-theta[:,a])/2
   u=np.cos(phase+off-w*(time-(.5 if g else 0)))
   out[g,a]=(u@spl[g,a].T).T.reshape(2,nz,ny,nx)
 return out
dense=defaultdict(list)
for row in read('dense.csv'):dense[int(row['case'])].append(row)
max_dense=max_denergy=max_peak=0;vals=0
for case,z in dense.items():
 r=z[0];shape=tuple(int(r[k]) for k in ('nx','ny','nz'));nx,ny,nz=shape;eps=float(r['eps']);dx=np.array([float(r[k]) for k in ('dx','dy','dz')]);s=299792458.*float(r['dt'])/dx
 rates=np.array([float(r[k]) for k in ('rx','ry','rz')]);thick=tuple(int(r[k]) for k in ('tx','ty','tz'))
 def raw(e,h):
  return np.array([[float(row[f'{g}{a}{b}']) for g in (e,h) for a in range(3) for b in range(2)] for row in z]).T.reshape(2,3,2,nz,ny,nx)
 q=raw('E','H');native=raw('F','J');n,peak=kernel(q,s,eps,thick,rates,int(r['steps']))
 err=np.max(abs(n-native));en=max(abs(energy(q,eps,dx)-float(r['U0'])),abs(energy(n,eps,dx)-float(r['U1'])))/float(r['U0'])
 assert err<1e-11 and en<1e-11 and abs(peak-float(r['peak']))<1e-11
 max_dense=max(max_dense,err);max_denergy=max(max_denergy,en);max_peak=max(max_peak,abs(peak-float(r['peak'])));vals+=n.size
samples=defaultdict(list)
for row in read('samples.csv'):samples[(int(row['case']),int(row['stage']))].append(row)
summary=read('summary.csv');records=[];max_init=max_replay=max_ref=0;replayed=0
for r in summary:
 case=int(r['case']);ppw=int(r['ppw']);angle=int(r['angle']);C=float(r['C']);th=int(r['thick']);shape=tuple(int(r[k]) for k in ('nx','ny','nz'));nx,ny,nz=shape
 eps=float(r['eps']);dx=np.array([float(r[k]) for k in ('dx','dy','dz')]);s=299792458.*float(r['dt'])/dx
 sigma=.65*ppw;theta0=2*np.pi/ppw;X=theta0+np.linspace(-1,1,97)*4/sigma;Y=np.full_like(X,2*np.pi/ny if angle else 0)
 theta=np.stack([X,Y,np.zeros_like(X)],axis=1);weight=np.exp(-.5*(sigma*(X-theta0))**2);w,sp=modes(theta,s,eps,np.array([0,0,1.]),weight)
 ctr=np.array([float(r['center']),0,0]);thick=(th,0,0)
 # For all packets the full incoming/outgoing analytic spectral fields
 # independently validate the native reference energies and initial line.
 q=field(shape,theta,w,sp,ctr,0);early=field(shape,theta,w,sp,ctr,int(r['early_step']));final=field(shape,theta,w,sp,ctr,int(r['steps']))
 ini=energy(q,eps,dx,thick)
 er=energy(early,eps,dx,thick)/ini;fr=energy(final,eps,dx,thick)/ini
 e0=np.array([[float(z[k]) for k in ('Ex','Ey','Ez','Gx','Gy','Gz')] for z in samples[(case,0)]]).T
 expected=q.sum(axis=2).reshape(6,nz,ny,nx)[:,0,0,:];mi=np.max(abs(e0-expected))
 assert mi<1e-12 and abs(er-float(r['early_expected']))<1e-11 and abs(fr-float(r['final_expected']))<1e-11
 max_init=max(max_init,mi);max_ref=max(max_ref,abs(er-float(r['early_expected'])),abs(fr-float(r['final_expected'])))
 # Representative eight end-to-end split field replays covering both angles,
 # coarse/fine, both Courant factors and thicknesses.
 if ppw in (8,16) and ((C==.6 and th==ppw) or (C==.85 and th==2*ppw)):
  re,peak=kernel(q,s,eps,thick,[.8,0,0],int(r['early_step']))
  rf,pk=kernel(re,s,eps,thick,[.8,0,0],int(r['steps'])-int(r['early_step']))
  for stage,a in [(1,re),(2,rf)]:
   outv=a.sum(axis=2).reshape(6,nz,ny,nx)[:,0,0,:]
   native=np.array([[float(z[k]) for k in ('Ex','Ey','Ez','Gx','Gy','Gz')] for z in samples[(case,stage)]]).T
   err=np.max(abs(outv-native));assert err<1e-10;max_replay=max(max_replay,err)
  assert abs(energy(rf,eps,dx)-float(r['final_proxy']))/float(r['initial_proxy'])<1e-10
  assert abs(max(peak,pk)-float(r['peak_split']))<1e-10
  a=rf.sum(axis=2);b=final.sum(axis=2);diff=a[:,:,:, :,th:nx-th]-b[:,:,:, :,th:nx-th]
  errfrac=np.prod(dx)/2*(eps*np.sum(diff[0]**2)+np.sum(diff[1]**2))/ini
  assert abs(errfrac-float(r['final_difference_relative']))<1e-10
  replayed+=1
 assert float(r['peak_split'])/float(r['initial_peak'])<1.2
 assert float(r['early_error_rms'])<1e-3
 assert float(r['final_difference_relative'])<1e-3
 records.append(dict(case=case,ppw=ppw,angle=angle,C=C,thickness=th,final_interior=float(r['final_interior']),outgoing_reference=fr,difference_relative=float(r['final_difference_relative']),early_rms=float(r['early_error_rms']),peak_ratio=float(r['peak_split'])/float(r['initial_peak'])))
with open(out/'reference.csv','w') as f:
 wri=csv.DictWriter(f,fieldnames=list(records[0]));wri.writeheader();wri.writerows(records)
print('dense cases',len(dense),'actual split values',vals,'max exact split discrepancy',max_dense,'proxy relative',max_denergy,'peak diff',max_peak)
print('packet configurations',len(records),'independent analytic initial line max',max_init,'analytic reference energy max diff',max_ref)
print('independent full split replay selected',replayed,'max field error',max_replay)
for angle in (0,1):
 for ppw in (8,12,16):
  for width in (1,2):
   a=[r for r in records if r['angle']==angle and r['ppw']==ppw and r['thickness']==ppw*width]
   print('angle',angle,'ppw',ppw,'width',width,'max error energy',max(r['difference_relative'] for r in a),'max final interior',max(r['final_interior'] for r in a))
# Full independent corner numerical replay with physically split Fourier input.
N=24;dx=np.ones(3)*600e-9/8;eps=2.25;dt=.7*np.sqrt(eps)*dx[0]/(299792458.*np.sqrt(3));s=299792458.*dt/dx
abc=np.array([(a,b,c) for a in range(1,8) for b in range(1,8) for c in range(1,8)])
theta=2*np.pi*abc/N;weight=np.exp(-.5*np.sum((abc-4)**2,axis=1)/1.45**2);w,sp=modes(theta,s,eps,np.array([.2,.7,1.]),weight)
q=field((N,N,N),theta,w,sp,np.array([12,12,12]),0)
rows=[z for z in read('corner.csv') if z['case']=='3'];base=energy(q,eps,dx);basein=energy(q,eps,dx,(6,6,6));done=0;peak=np.max(abs(q));maxerr=0
for row in rows[1:]:
 step=int(row['step']);q,pk=kernel(q,s,eps,(6,6,6),[.65]*3,step-done);done=step;peak=max(peak,pk)
 e=energy(q,eps,dx)/base;v=energy(q,eps,dx,(6,6,6))/basein
 error=max(abs(e-float(row['energy_relative'])),abs(v-float(row['interior_relative'])),abs(peak-float(row['peak_split'])))
 assert error<1e-10;maxerr=max(maxerr,error)
vtk=(p/'corner_final.vtk').read_text().splitlines();fields=q.sum(axis=2).reshape(6,N**3);err=0
for i,label in enumerate(('Ex_edge','Ey_edge','Ez_edge','Gx_face','Gy_face','Gz_face')):
 j=vtk.index(f'SCALARS {label} double 1')+2;data=np.array(list(map(float,vtk[j:j+N**3])));err=max(err,np.max(abs(data-fields[i])))
assert err<1e-10
print('corner independent 600-step full field values',fields.size,'max raw difference',err,'max history diff',maxerr,'final proxy',energy(q,eps,dx)/base,'final interior',energy(q,eps,dx,(6,6,6))/basein)
