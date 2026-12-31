import csv,sys
from pathlib import Path
import numpy as np
d=Path(sys.argv[1]);r,=[r for r in csv.DictReader(open(d/'summary.csv')) if r['N']=='32' and r['geometry']=='1' and float(r['epsilon'])==2.25 and float(r['C'])==.9 and float(r['mx'])==1]
n=int(r['N']);N=n**3;dx=np.array([float(r[k]) for k in ('dx','dy','dz')]);dt=float(r['dt']);eps=float(r['epsilon']);steps=int(r['steps']);m=np.array([float(r[k]) for k in ('mx','my','mz')]);theta=2*np.pi*m/n;s=299792458*dt/dx
v=(d/'vector_mode.vtk').read_text().splitlines()
assert f'DIMENSIONS {n} {n} {n}' in v
spacing=next(x for x in v if x.startswith('SPACING '));assert list(map(float,spacing.split()[1:]))==list(dx)
kap=s*np.sin(theta/2);direction=kap/np.linalg.norm(kap);e=np.cross(direction,[.2,.7,1]);e/=np.linalg.norm(e);h=np.sqrt(eps)*np.cross(direction,e);w=2*np.arcsin(np.linalg.norm(kap)/np.sqrt(eps))
k,j,i=np.indices((n,n,n));phase=theta[0]*i+theta[1]*j+theta[2]*k
tags=['Ex_edge','Ey_edge','Ez_edge','Gx_face','Gy_face','Gz_face']
fields=[]
for tag in tags:
 start=v.index(f'SCALARS {tag} double 1')+2;fields.append(np.array(list(map(float,v[start:start+N]))).reshape(n,n,n))
err=[]
for a in range(3):
 err.append(np.max(abs(fields[a]-e[a]*np.cos(phase+theta[a]/2-w*steps))))
 err.append(np.max(abs(fields[3+a]-h[a]*np.cos(phase+(sum(theta)-theta[a])/2-w*(steps-.5)))))
assert max(err)<1e-11
count=0
for row in csv.DictReader(open(d/'samples.csv')):
 if row['case']!=r['case']:continue
 idx=tuple(int(row[k]) for k in ('k','j','i'))
 for a,key in enumerate(('Ex','Ey','Ez','Gx','Gy','Gz')):
  assert fields[a][idx]==float(row[key]);count+=1
# Independent full volume scaled Gauss via NumPy periodic rolls.
de=sum(s[a]*(fields[a]-np.roll(fields[a],1,axis=2-a)) for a in range(3))*eps
dh=sum(s[a]*(np.roll(fields[3+a],-1,axis=2-a)-fields[3+a]) for a in range(3))
assert np.max(abs(de))<1e-11 and np.max(abs(dh))<1e-11
print('VTK',N,'index anchors; actual staggered scalar values',6*N,'max analytic difference',max(err),'sample exact equality',count,'full scaled Gauss max',np.max(abs(de)),np.max(abs(dh)))
