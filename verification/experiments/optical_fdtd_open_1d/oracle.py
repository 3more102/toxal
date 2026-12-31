import csv,math,sys
import numpy as np
from collections import defaultdict
from pathlib import Path
root=Path(sys.argv[1]);out=Path(sys.argv[2]);out.mkdir(exist_ok=True,parents=True)
def read(name):return list(csv.DictReader(open(root/name)))
summ=read('summary.csv');fields=defaultdict(list);hist=defaultdict(list)
for name,c in [('fields.csv',fields),('history.csv',hist),('dense.csv',defaultdict(list))]:
 for r in read(name):c[int(r['case'])].append(r)
 if name=='dense.csv':dense=c
records=[]
def energy(dx,s,eps,e,h):
 w=np.ones_like(e);w[[0,-1]]=.5
 return dx*(np.dot(w*eps,e*e)+np.dot(h,h-s*np.diff(e)))/2
for r in summ:
 i=int(r['case']);N=int(r['N']);ppw=int(r['ppw']);C=float(r['C']);n=float(r['index']);yr=float(r['admittance_ratio']);steps=int(r['steps']);dx=float(r['dx']);dt=float(r['dt']);s=299792458.*dt/dx
 d=fields[i];E0=np.array([float(q['E0']) for q in d]);H0=np.array([float(q['H0']) for q in d[:-1]]);E=np.array([float(q['Efinal']) for q in d]);H=np.array([float(q['Hfinal']) for q in d[:-1]])
 theta0=2*np.pi/ppw; sigma=1.2*ppw;th=theta0+np.linspace(-1,1,129)*5/sigma;w=2*np.arcsin(C*np.sin(th/2));a=np.exp(-.5*(sigma*(th-theta0))**2);a/=sum(a)
 refl=(np.cos(th/2)-yr*np.cos(w/2))/(np.cos(th/2)+yr*np.cos(w/2))
 def Eref(j,t):return np.cos(np.outer(j-8*ppw,th)-t*w)@a+np.cos(np.outer(2*(N-1)-j-8*ppw,th)-t*w)@(a*refl)
 def Href(j,t):return n*(np.cos(np.outer(j+.5-8*ppw,th)-t*w)@a-np.cos(np.outer(2*(N-1)-j-.5-8*ppw,th)-t*w)@(a*refl))
 e0=Eref(np.arange(N),0);h0=Href(np.arange(N-1),-.5);ef=Eref(np.arange(N),steps);hf=Href(np.arange(N-1),steps-.5)
 assert max(abs(e0-E0))<1e-12 and max(abs(h0-H0))<1e-12
 # Left-boundary truncation and finite Fourier quadrature tails are expected
 # to cause a very small discrepancy (not a globally exact open solution).
 rms=np.sqrt(np.mean((E-ef)**2));hrms=np.sqrt(np.mean((H-hf)**2))
 initial=float(r['initial']);final=float(r['final']);left=float(r['left']);right=float(r['right'])
 ledger=abs(initial-final-left-right)/initial
 assert ledger<1e-10 and left>=0 and right>=0
 eps=np.ones(N)*n*n
 echeck=max(abs(initial-energy(dx,s,eps,E0,H0)),abs(final-energy(dx,s,eps,E,H)))/initial
 assert echeck<1e-10
 prev=initial
 for x in hist[i]:
  U=float(x['energy']);assert U<=prev+1e-11*initial;prev=U
  assert abs(initial-U-float(x['left'])-float(x['right']))<1e-10*initial
 ref_energy=energy(dx,s,eps,ef,hf)/energy(dx,s,eps,e0,h0)
 spec=np.dot(a*a*np.cos(w/2)**2,refl*refl)/np.sum(a*a*np.cos(w/2)**2)
 records.append(dict(case=i,ppw=ppw,C=C,index=n,yr=yr,E_rms=rms,H_rms=hrms,reflect_native=final/initial,reflect_packet_ref=ref_energy,reflect_spectral_ref=spec,reflect_continuum=((1-yr)/(1+yr))**2,ledger_rel=ledger,energy_rel=echeck,left_frac=left/initial))
 assert rms<1e-5 and hrms<2e-5,(i,rms,hrms)
 assert abs(final/initial-ref_energy)<1e-5
# Independent dense linear equations: build incidence, trapezoidal E mass
# and admittance matrices, use a block update obtained by matrix algebra.
de=0;dl=0;nd=0
for i,rows in dense.items():
 r=rows[0];N=int(r['N']);dx=float(r['dx']);s=299792458.*float(r['dt'])/dx;steps=int(r['steps'])
 Y=np.zeros(N);Y[0]=float(r['Yl']);Y[-1]=float(r['Yr'])
 eps=np.array([float(q['eps']) for q in rows]);m=eps.copy();m[[0,-1]]*=.5
 D=np.zeros((N-1,N));j=np.arange(N-1);D[j,j]=-1;D[j,j+1]=1
 mass=np.diag(m);Z=np.diag(Y);A=np.linalg.inv(mass+s*Z/2)
 E=np.array([float(q['E0']) for q in rows]);H=np.array([float(q['H0']) for q in rows[:-1]]);initial=energy(dx,s,eps,E,H)
 left=right=0.
 for _ in range(steps):
  H=H-s*D@E
  nextE=A@((mass-s*Z/2)@E+s*D.T@H)
  avg=(E+nextE)/2
  left+=dx*s*Y[0]*avg[0]**2;right+=dx*s*Y[-1]*avg[-1]**2
  E=nextE
 nativeE=np.array([float(q['Efinal']) for q in rows]);nativeH=np.array([float(q['Hfinal']) for q in rows[:-1]])
 err=max(np.max(abs(E-nativeE)),np.max(abs(H-nativeH)))
 ledger=max(abs(left-float(r['left'])),abs(right-float(r['right'])),abs(energy(dx,s,eps,E,H)-float(r['final'])))/initial
 assert err<1e-12 and ledger<1e-11
 de=max(de,err);dl=max(dl,ledger);nd+=len(E)+len(H)
with open(out/'reference.csv','w') as f:
 wri=csv.DictWriter(f,fieldnames=list(records[0]));wri.writeheader();wri.writerows(records)
print('pulse cases',len(records),'field rows',sum(map(len,fields.values())),'history rows',sum(map(len,hist.values())))
for k in ('E_rms','H_rms','ledger_rel','energy_rel','left_frac'):
 print('max',k,max(r[k] for r in records))
print('max reflected fraction disagreement',max(abs(r['reflect_native']-r['reflect_packet_ref']) for r in records))
for ppw in (12,24,48):
 a=[r['reflect_native'] for r in records if r['ppw']==ppw and r['yr']==1.]
 print('continuum matched ppw',ppw,'max reflected fraction',max(a),'min',min(a))
print('dense independent cases',len(dense),'field observations',nd,'max field diff',de,'max ledger diff',dl)
