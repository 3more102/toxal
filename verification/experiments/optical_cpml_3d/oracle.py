import csv,sys,itertools
from pathlib import Path
from collections import defaultdict
import numpy as np
p=Path(sys.argv[1]);out=Path(sys.argv[2]);out.mkdir(exist_ok=True,parents=True)
def read(n):return list(csv.DictReader(open(p/n)))
def bucket(n,keys):
 d=defaultdict(list)
 for r in read(n):d[tuple(int(r[k])for k in keys)].append(r)
 return d
def coeff(shape,thick,rates,alpha,kappa):
 c=[]
 for g in range(2):
  row=[]
  for axis,n in enumerate(shape):
   t=thick[axis];x=np.arange(n)+.5*g
   f=np.maximum(0,np.maximum((t-x)/max(t,1),(x-(n-t))/max(t,1))) if t else np.zeros(n)
   sigma=rates[axis]*f**3;k=1+(kappa[axis]-1)*f**3
   a=np.where(f>0,alpha[axis]*(1-f),0.)
   # independent direct convolution coefficients with explicit safe
   # division and expm1 evaluation in vector arrays.
   b=np.exp(-sigma/k-a);den=k*(sigma+k*a)
   A=np.divide(sigma*np.expm1(-sigma/k-a),den,out=np.zeros_like(sigma),where=den!=0)
   b=np.where(sigma>0,b,1.)
   dim=[1,1,1];dim[2-axis]=n
   row.append(tuple(t.reshape(dim)for t in (b,A,1/k)))
  c.append(row)
 return c
def advance(F,M,s,eps,co,steps):
 for _ in range(steps):
  for g in (1,0):
   other=F[1-g]
   for a in range(3):
    b=(a+1)%3;c=(a+2)%3
    if g:
     db=np.roll(other[c],-1,axis=2-b)-other[c]
     dc=np.roll(other[b],-1,axis=2-c)-other[b]
    else:
     db=other[c]-np.roll(other[c],1,axis=2-b)
     dc=other[b]-np.roll(other[b],1,axis=2-c)
    B,A,K=co[g][b];M[g,a,0]=B*M[g,a,0]+A*db
    B,A,L=co[g][c];M[g,a,1]=B*M[g,a,1]+A*dc
    v=s[b]*(K*db+M[g,a,0])-s[c]*(L*dc+M[g,a,1])
    if g:F[g,a]-=v
    else:F[g,a]+=v/eps
 return F,M
def field_energy(F,eps):
 return .5*(eps*np.sum(F[0]**2)+np.sum(F[1]**2))
dense=bucket('dense.csv',['id']);dmax=0;fields=0
for (id,),rows in dense.items():
 r=rows[0];shape=tuple(int(r[x])for x in ('nx','ny','nz'));nx,ny,nz=shape
 dx=np.array([float(r[x])for x in ('dx','dy','dz')]);s=299792458*float(r['dt'])/dx;eps=float(r['eps']);rate=float(r['rate']);k=float(r['kappa'])
 def fields_for(a,b):
  return np.array([[float(r[g+str(i)])for g in (a,b)for i in range(3)]for r in rows]).T.reshape(2,3,nz,ny,nx)
 def mem_for(a,b):
  return np.array([[float(r[g+str(i)+str(j)])for g in (a,b)for i in range(3)for j in range(2)]for r in rows]).T.reshape(2,3,2,nz,ny,nx)
 F=fields_for('E','H');M=mem_for('A','B');expected=fields_for('F','J');em=mem_for('U','V')
 c=coeff(shape,[1]*3,[rate,.8*rate,.5*rate],[.06,.04,.02],[k]*3)
 F,M=advance(F,M,s,eps,c,int(r['steps']))
 err=max(np.max(abs(F-expected)),np.max(abs(M-em)))
 assert err<2e-12,(id,err);dmax=max(dmax,err);fields+=F.size+M.size
print('dense arbitrary cases',len(dense),'field/history values',fields,'max difference',dmax,flush=True)
mon=bucket('monitor.csv',['id']);sample=bucket('samples.csv',['id','stage'])
max_initial=0.;max_reference=0.;max_field=0.;max_mon=0.;replayed=0
def modes(r):
 shape=tuple(int(r[x])for x in ('nx','ny','nz'))
 eps=float(r['eps']);dx=np.array([float(r[x])for x in ('dx','dy','dz')]);s=299792458*float(r['dt'])/dx
 tx0,ty,sigma,center=map(lambda k:float(r[k]),('tx','ty','sigma','center'))
 tx=tx0+np.linspace(-1,1,81)*3.8/sigma
 x=s[0]*np.sin(tx/2);y=s[1]*np.sin(ty/2);norm=np.hypot(x,y)
 omega=2*np.arcsin(norm/np.sqrt(eps));weight=np.exp(-.5*(sigma*(tx-tx0))**2);weight/=weight.sum()
 return shape,eps,s,tx,ty,center,omega,weight,np.sqrt(eps)*y/norm,-np.sqrt(eps)*x/norm
def exact(x,y,t,sp):
 shape,eps,s,tx,ty,center,w,weight,hx,hy=sp
 phase=np.asarray(x)[...,None]*tx+np.asarray(y)[...,None]*ty-center*tx-np.asarray(t)[...,None]*w
 return np.stack([np.cos(phase)@weight,np.cos(phase+ty/2+w/2)@(weight*hx),np.cos(phase+tx/2+w/2)@(weight*hy)],axis=-1)
def flux(F,er,hr,i,s):
 ez=F[0,2,0,:,i]
 hy=(F[1,1,0,:,i-1]+F[1,1,0,:,i])/2+s[0]*(F[0,2,0,:,i+1]-F[0,2,0,:,i-1])/4
 return -np.mean(ez*hy),-np.mean((ez-er)*(hy-hr))
records=[]
for r in read('summary.csv'):
 id=int(r['id']);method=int(r['method']);ppw=int(r['ppw']);angle=int(r['angle']);th=int(r['thick'])
 sp=modes(r);shape,eps,s,*_=sp;nx,ny,nz=shape;i=int(r['monitor']);steps=int(r['steps']);stride=int(r['stride'])
 a=mon[(id,)];time=np.array([int(x['step'])for x in a])
 y=np.arange(ny)[None,:];tt=time[:,None]
 ef=exact(i,y,tt,sp);el=exact(i-1,y,tt,sp);eh=exact(i+1,y,tt,sp)
 er=ef[:,:,0];hr=(el[:,:,2]+ef[:,:,2])/2+s[0]*(eh[:,:,0]-el[:,:,0])/4
 inc=-np.mean(er*hr,axis=1);ref=np.array([float(x['incident_exact'])for x in a])
 eq=np.max(abs(inc-ref));assert eq<1e-11,(id,eq);max_reference=max(max_reference,eq)
 # All monitor integration uses actual signed native history; independent
 # trapezoidal integration independently recomputes both directional residuals.
 diff=np.array([float(x['reference_difference'])for x in a])
 ii=np.trapezoid(np.maximum(0,inc),time);back=np.trapezoid(np.maximum(0,-diff),time);forward=np.trapezoid(np.maximum(0,diff),time)
 assert abs(ii-float(r['incident_flux_integral']))<1e-9
 assert abs(back-float(r['backward_diff_flux_integral']))<1e-9
 assert abs(forward-float(r['forward_diff_flux_integral']))<1e-9
 X=np.arange(nx)[None,:];Y=np.arange(ny)[:,None];e=exact(X,Y,0,sp)
 F=np.zeros((2,3,nz,ny,nx));F[0,2]=np.broadcast_to(e[:,:,0],(nz,ny,nx));F[1,0]=np.broadcast_to(e[:,:,1],(nz,ny,nx));F[1,1]=np.broadcast_to(e[:,:,2],(nz,ny,nx));M=np.zeros((2,3,2,nz,ny,nx))
 orig=np.array([[float(x[k])for k in ('Ez','Gx','Gy')]for x in sample[(id,0)]])
 err=np.max(abs(e[0]-orig));assert err<1e-12;max_initial=max(max_initial,err)
 # Independently replay selected both CPML variants at all three angles,
 # resolutions, materials and Courant numbers, with monitor time series,
 # not merely final energies. Split native baseline is historical control.
 chosen=(method==1 and ((ppw==8 and angle==0 and th==ppw)or(ppw==12 and angle==45)or(ppw==16 and angle==70))) or (method==2 and ((ppw==16 and angle==0)or(ppw==8 and angle==45 and th==2*ppw)or(ppw==12 and angle==70)))
 if chosen:
  co=coeff(shape,[th,0,0],[float(r['rate']),0,0],[float(r['alpha']),0,0],[float(r['kappa']),1,1])
  e0=field_energy(F,eps);prev=0
  for j,t in enumerate(time[1:],1):
   F,M=advance(F,M,s,eps,co,int(t-prev));prev=t
   f,d=flux(F,er[j],hr[j],i,s)
   err=max(abs(f-float(a[j]['total'])),abs(d-float(a[j]['reference_difference'])));max_mon=max(max_mon,err)
  ev=np.stack((F[0,2,0,0],F[1,0,0,0],F[1,1,0,0]),axis=-1)
  target=np.array([[float(x[k])for k in ('Ez','Gx','Gy')]for x in sample[(id,1)]])
  err=np.max(abs(ev-target));max_field=max(max_field,err)
  assert err<1e-10 and max_mon<1e-10
  assert abs(field_energy(F,eps)/e0-float(r['energy_final_fraction']))<1e-10
  replayed+=1
 records.append([id,method,ppw,angle,th,float(r['group_angle']),back/ii,forward/ii,float(r['energy_final_fraction']),float(r['interior_final_fraction']),int(chosen)])
with open(out/'pulse_reference.csv','w')as f:
 w=csv.writer(f);w.writerow(['id','method','ppw','angle','thick','group_angle','backward_diff_flux_fraction','forward_diff_flux_fraction','final_energy_fraction','interior_fraction','independent_replay']);w.writerows(records)
print('pulse cases',len(records),'exact initial',max_initial,'analytic incident flux',max_reference,'full replays',replayed,'max field',max_field,'max monitor',max_mon,flush=True)
# Long-time case 3 independently replay all time milestones.
rows=[r for r in read('late.csv')if r['id']=='3'];
if not rows:sys.exit(0)
N=12;shape=(N,N,N);dx=np.array([600e-9/10,600e-9/11,600e-9/12]);eps=2.25;C=.95
dt=C*np.sqrt(eps)/(299792458*np.linalg.norm(1/dx));s=299792458*dt/dx
z,y,x=np.indices((N,N,N))
def A(x,y,z):return np.exp(-((x-6.)**2+(y-6.)**2+(z-6.)**2)/3)
F=np.zeros((2,3,N,N,N));F[1,0]=A(x,y+1,z)-A(x,y,z);F[1,1]=-(A(x+1,y,z)-A(x,y,z))*dx[1]/dx[0]
M=np.zeros((2,3,2,N,N,N));co=coeff(shape,[3]*3,[.65]*3,[.05]*3,[3]*3)
base=field_energy(F,eps);prev=0;max_error=0.
for r in rows:
 t=int(r['step']);F,M=advance(F,M,s,eps,co,t-prev);prev=t
 err=abs(field_energy(F,eps)/base-float(r['total_relative']));max_error=max(max_error,err)
assert max_error<1e-10
print('6000-step independent long-time all-axis energy history max difference',max_error,'last ratio',field_energy(F,eps)/base)
if len(sys.argv)>3:
 lines=Path(sys.argv[3]).read_text().splitlines()
 assert 'DIMENSIONS 12 12 12' in lines and 'POINT_DATA 1728' in lines
 max_vtk=0.
 for label,arr in zip(('Ex_edge','Ey_edge','Ez_edge','Gx_face','Gy_face','Gz_face'),F.reshape(6,-1)):
  i=lines.index('SCALARS '+label+' double 1')+2;native=np.array(list(map(float,lines[i:i+N**3])))
  max_vtk=max(max_vtk,np.max(abs(native-arr)))
 for g in range(2):
  for a in range(3):
   for b in range(2):
    label=('G'if g else 'E')+f'_memory_{a}{b}'
    i=lines.index('SCALARS '+label+' double 1')+2;native=np.array(list(map(float,lines[i:i+N**3])))
    max_vtk=max(max_vtk,np.max(abs(native-M[g,a,b].ravel())))
 assert max_vtk<1e-10
 print('VTK full field and 12 history samples',18*N**3,'max difference',max_vtk)
