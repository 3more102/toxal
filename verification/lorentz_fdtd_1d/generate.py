import numpy as np
from scipy.linalg import expm
import sys,csv,math
import mpmath as mp
mp.mp.dps=60
rng=np.random.default_rng(20261231)
C=299792458.
f=open(sys.argv[1],'w');w=csv.writer(f)
case=0
def emit(kind,dx,dt,steps,mat,e,h,p,v,mode=0,domain=0,amp=None):
 global case
 w.writerow(['R',case,kind,len(e),dx,dt,steps,mode,domain,*([] if amp is None else [q for a in amp for q in (a.real,a.imag)])])
 for i in range(len(e)):w.writerow(['V',case,i,*mat[i],e[i],h[i],p[i],v[i]])
 case+=1
# Independent seeded heterogeneous oscillator inputs, including stiff and
# mixed zero-strength nodes. Optical SI dt; dimensionless frequency ratios.
for n in [3,5,8]:
 for gamma in [0.,.05,1.,10.]:
  for d in [.015,.4,4.,80.]:
   dx=20e-9; dt=.45*dx/C; mat=[]
   for i in range(n):
    strength=0. if i%3==0 else .2+float(rng.uniform(0,2))
    mat.append([1.2+float(rng.uniform(0,2)),strength,2*d/dt,2*gamma/dt])
   e,h,p,v=rng.normal(0,.2,(4,n));p[::3]=0;v[::3]=0
   emit(0,dx,dt,47,mat,e,h,p,v)
# Fourier mode exact continuum initial staggered H at negative half-step.
for strength,gamma,mode in [(.4,0.,1),(.4,2.,1),(1.7,.5,2)]:
 for N in [32,64,128,256]:
  L=1.5e-6; tau=.5; steps=N*2;dx=L/N;dt=tau*L/C/steps
  om=6.5;eps=1.8;k=2*math.pi*mode
  A=np.array([[0,-1j*k/eps,0,-om/eps],[-1j*k,0,0,0],[0,0,0,om],[om*strength,0,-om,-gamma]],complex)
  amp=np.array([.4+.1j,.15-.2j,.08+.04j,-.06+.02j])
  Hprev=(expm(A*(-tau/steps/2))@amp)[1]
  phase=np.exp(1j*k*np.arange(N)/N);hp=np.exp(1j*k*(np.arange(N)+.5)/N)
  e=np.real(amp[0]*phase);h=np.real(Hprev*hp);p=np.real(amp[2]*phase);v=np.real(amp[3]*phase)
  mat=np.tile([eps,strength,om*C/L,gamma*C/L],(N,1))
  emit(1,dx,dt,steps,mat,e,h,p,v,mode,L,amp)
# Exact lossless Lorentz-Yee discrete dispersion branches. Store complex
# mode amplitude plus Omega (in domain metadata for this case kind).
for d0 in [.03,.4,2.5]:
 for strength in [.2,1.5]:
  for mode in [1,5]:
   N=48;dx=25e-9;dt=.55*dx/C;eps=1.7;steps=173
   omega=2*d0/dt
   d=mp.mpf(float(omega))*mp.mpf(float(dt))/2
   s=mp.mpf(C)*mp.mpf(float(dt))/mp.mpf(float(dx))
   S=s*s*mp.sin(mp.pi*mode/N)**2
   A=mp.mpf(eps)*(d*d+1)+mp.mpf(strength)*d*d
   B=mp.mpf(eps)*d*d+S*(d*d+1)+mp.mpf(strength)*d*d
   disc=mp.sqrt(B*B-4*A*S*d*d)
   roots=[2*S*d*d/(B+disc),(B+disc)/(2*A)]
   for branch,y in enumerate(roots):
    Om=2*mp.asin(mp.sqrt(y));chi=mp.mpf(strength)*d*d*(1-y)/(d*d*(1-y)-y)
    h=s*mp.sin(mp.pi*mode/N)/mp.sin(Om/2)
    v=-1j*mp.tan(Om/2)/d*chi
    amp=np.array([complex(1),complex(h),complex(chi),complex(v)])
    amp*=.3/np.max(abs(amp))
    phase=np.exp(2j*np.pi*mode*np.arange(N)/N);hp=np.exp(2j*np.pi*mode*(np.arange(N)+.5)/N)
    E=np.real(amp[0]*phase);H=np.real(amp[1]*np.exp(.5j*float(Om))*hp);P=np.real(amp[2]*phase);V=np.real(amp[3]*phase)
    mat=np.tile([eps,strength,omega,0.],(N,1))
    emit(2,dx,dt,steps,mat,E,H,P,V,mode,float(Om),amp)
f.close()
print(case,'fixtures')
