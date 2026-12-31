import csv,sys,math
from pathlib import Path
from collections import defaultdict
import numpy as np
p=Path(sys.argv[1]);out=Path(sys.argv[2]);out.mkdir(exist_ok=True,parents=True)
def read(name):return list(csv.DictReader(open(p/name)))
summ=read('summary.csv');samples=defaultdict(list);dense=defaultdict(list)
for name,d in [('samples.csv',samples),('dense.csv',dense)]:
 for r in read(name):d[int(r['case'])].append(r)
rows=[]
for r in summ:
 case=int(r['case']);N=int(r['N']);eps=float(r['epsilon']);C=float(r['C']);dt=float(r['dt']);steps=int(r['steps'])
 dx=np.array([float(r[k]) for k in ('dx','dy','dz')]);m=np.array([float(r[k]) for k in ('mx','my','mz')]);theta=2*np.pi*m/N;s=299792458.*dt/dx
 kap=s*np.sin(theta/2);direction=kap/np.linalg.norm(kap);ev=np.cross(direction,[.2,.7,1]);ev/=np.linalg.norm(ev);hv=np.sqrt(eps)*np.cross(direction,ev)
 w=2*np.arcsin(np.linalg.norm(kap)/np.sqrt(eps));wc=np.linalg.norm(s*theta)/np.sqrt(eps)
 assert abs(w-float(r['omega_discrete']))<1e-14
 assert abs(wc-float(r['omega_continuum']))<1e-14
 ijk=np.array([[int(z[k]) for k in ('i','j','k')] for z in samples[case]]);phase=ijk@theta
 E=np.array([[float(z[k]) for k in ('Ex','Ey','Ez')] for z in samples[case]])
 H=np.array([[float(z[k]) for k in ('Gx','Gy','Gz')] for z in samples[case]])
 exactE=np.cos(phase[:,None]+theta/2-w*steps)*ev
 exactH=np.cos(phase[:,None]+(sum(theta)-theta)/2-w*(steps-.5))*hv
 errE=np.max(abs(E-exactE));errH=np.max(abs(H-exactH))
 assert errE<1e-11 and errH<1e-11
 U0=float(r['initial_energy']);U1=float(r['final_energy']);rel=abs(U1-U0)/U0
 assert rel<1e-10
 div=max(float(r[k]) for k in ('initial_divE','final_divE','initial_divH','final_divH'))
 assert div<1e-10
 # Analytic periodic spatial mode average; full-grid phase-only RMS
 # versus continuum-frequency wave using same polarization.
 er=np.sqrt(2/3)*abs(np.sin((w-wc)*steps/2))
 hr=np.sqrt(2*eps/3)*abs(np.sin((w-wc)*(steps-.5)/2))
 assert abs(er-float(r['E_rms_continuum']))<1e-12
 assert abs(hr-float(r['H_rms_continuum']))<1e-12
 rows.append(dict(case=case,N=N,geom=r['geometry'],eps=eps,C=C,mx=m[0],my=m[1],mz=m[2],max_sample_E=errE,max_sample_H=errH,energy_relative=rel,div_max=div,relative_frequency_error=abs(w-wc)/wc,continuum_phase_E_rms=er,continuum_phase_H_rms=hr))
# Independently dense signed discrete incidence matrices, exact adjoint
maxstate=maxenergy=maxdiv=0;observations=0
for id,z in dense.items():
 r=z[0];nx,ny,nz=[int(r[k]) for k in ('nx','ny','nz')];N=nx*ny*nz;eps=float(r['eps']);dt=float(r['dt']);dx=np.array([float(r[k]) for k in ('dx','dy','dz')]);s=299792458.*dt/dx
 grid=np.arange(N).reshape(nz,ny,nx)
 D=[]
 for a in range(3):
  mat=np.zeros((N,N));index=np.arange(N);adj=np.roll(grid,-1,axis=2-a).ravel();mat[index,index]=-s[a];mat[index,adj]+=s[a];D.append(mat)
 Zero=np.zeros_like(D[0]);X,Y,Z=D
 Curl=np.block([[Zero,-Z,Y],[Z,Zero,-X],[-Y,X,Zero]])
 DE=np.hstack([-X.T,-Y.T,-Z.T]);DH=np.hstack(D)
 def vec(keys):return np.array([[float(t[k]) for k in keys] for t in z]).T.ravel()
 E0=vec(('Ex0','Ey0','Ez0'));H0=vec(('Gx0','Gy0','Gz0'));E=E0.copy();H=H0.copy()
 U=lambda E,H: np.prod(dx)/2*(eps*np.dot(E,E)+np.dot(H,H-Curl@E))
 for _ in range(int(r['steps'])):
  H-=Curl@E;E+=Curl.T@H/eps
 en=vec(('Ex','Ey','Ez'));hn=vec(('Gx','Gy','Gz'))
 err=max(np.max(abs(E-en)),np.max(abs(H-hn)))
 energy=max(abs(U(E0,H0)-float(r['U0'])),abs(U(E,H)-float(r['U1'])))/U(E0,H0)
 div=max(np.max(abs(DE@E-DE@E0))*eps,np.max(abs(DH@H-DH@H0)))
 native_diag=[float(r[k]) for k in ('divE0','divE1','divH0','divH1')]
 ref_diag=[np.max(abs(DE@v))*eps for v in (E0,E)]+[np.max(abs(DH@v)) for v in (H0,H)]
 assert np.max(abs(np.array(native_diag)-ref_diag))<1e-12
 assert err<1e-11 and energy<1e-11 and div<1e-11
 maxstate=max(maxstate,err);maxenergy=max(maxenergy,energy);maxdiv=max(maxdiv,div);observations+=6*N
with open(out/'reference.csv','w') as f:
 w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
print('mode cases',len(rows),'sample vectors',sum(map(len,samples.values())),'sample component values',6*sum(map(len,samples.values())))
for k in ('max_sample_E','max_sample_H','energy_relative','div_max'):print(k,max(r[k] for r in rows))
for n in (8,16,32):
 a=[r for r in rows if r['N']==n and r['mx']==1]
 print('3D diagonal transverse mode N',n,'max relative freq err',max(r['relative_frequency_error'] for r in a),'max phase RMS E/H',max(r['continuum_phase_E_rms'] for r in a),max(r['continuum_phase_H_rms'] for r in a))
print('dense cases',len(dense),'values',observations,'max state',maxstate,'max energy',maxenergy,'max pointwise scaled Gauss change',maxdiv)
