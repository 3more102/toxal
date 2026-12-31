import csv,sys,collections,math
import numpy as np
from scipy.linalg import expm
import mpmath as mp
C=299792458.
def read(path):
 d=collections.defaultdict(dict)
 for r in csv.reader(open(path)):
  i=int(r[1])
  if r[0]=='R':d[i]['r']=r
  else:d[i].setdefault('v',[]).append(r)
 return d
fixtures=read(sys.argv[1]);native=read(sys.argv[2]);rows=[];md=me=mh=0;conv=collections.defaultdict(list);mp_count=0;mode_count=0;max_mode=0.;max_relation=0.
for i,f in fixtures.items():
 r=f['r'];kind,n=int(r[2]),int(r[3]);dx,dt=float(r[4]),float(r[5]);steps=int(r[6])
 m=np.array([list(map(float,x[3:7])) for x in f['v']]);state=np.array([list(map(float,x[7:11])) for x in f['v']]).T
 expected=np.array([list(map(float,x[3:7])) for x in native[i]['v']]).T
 eps,strength,omega,gamma=m.T
 s=C*dt/dx;d=omega*dt/2;g=gamma*dt/2
 def energy(q):
  E,H,P,V=q;osc=np.divide(P*P+V*V,strength,out=np.zeros(n),where=strength>0)
  return dx/2*np.sum(eps*E*E+H*(H-s*(np.roll(E,-1)-E))+osc)
 initial=energy(state);e,h,p,v=state.copy()
 removed=0.
 # Independent simultaneous 3x3 constitutive equation inversion for each
 # node, not the native eliminated scalar midpoint formula.
 matrices=np.zeros((n,3,3))
 matrices[:,0,0]=eps;matrices[:,0,1]=1
 matrices[:,1,1]=1;matrices[:,1,2]=-d
 matrices[:,2,0]=-d*strength;matrices[:,2,1]=d;matrices[:,2,2]=1+g
 for _ in range(steps):
  h=h-s*(np.roll(e,-1)-e); F=-s*(h-np.roll(h,1))
  B=np.stack([eps*e+p+F,p+d*v,(1-g)*v+d*(strength*e-p)],axis=1)
  sol=np.linalg.solve(matrices,B[...,None])[...,0]
  ne,np_,nv=sol.T
  # disabled oscillator constitutive equations equivalent to exact zero.
  assert np.max(abs(np_[strength==0]),initial=0)==0
  removed+=dx*np.sum(np.divide(2*g*((nv+v)/2)**2,strength,out=np.zeros(n),where=strength>0))
  e,p,v=ne,np_,nv
 q=np.stack([e,h,p,v])
 err=float(np.max(abs(q-expected)));md=max(md,err)
 en0,enf,loss=map(float,native[i]['r'][3:6]);en=energy(q)
 ledger=abs(enf+loss-en0)/max(en0,1e-300)
 ed=max(abs(initial-en0),abs(en-enf),abs(removed-loss))/en0;me=max(me,ed)
 assert err<2e-10 and ledger<2e-11 and ed<2e-10,(i,err,ledger,ed)
 # High-precision alternate local equation solve for 12 small-grid fixtures.
 hp=None
 if kind==0 and n==3 and i%4!=2:
  with mp.workdps(60):
   E,H,P,V=[[mp.mpf(float(a)) for a in z] for z in state];ss=mp.mpf(C)*mp.mpf(dt)/mp.mpf(dx)
   mat=[]
   for er,a,om,ga in m:
    er,a,om,ga=map(lambda x:mp.mpf(float(x)),(er,a,om,ga));dd=mp.mpf(dt)*om/2;gg=mp.mpf(dt)*ga/2
    mat.append((er,a,dd,gg))
   for _ in range(steps):
    H=[H[j]-ss*(E[(j+1)%n]-E[j]) for j in range(n)]
    for j,(er,a,dd,gg) in enumerate(mat):
     F=-ss*(H[j]-H[(j-1)%n])
     A=mp.matrix([[er,1,0],[0,1,-dd],[-dd*a,dd,1+gg]])
     B=mp.matrix([er*E[j]+P[j]+F,P[j]+dd*V[j],(1-gg)*V[j]+dd*(a*E[j]-P[j])])
     E[j],P[j],V[j]=mp.lu_solve(A,B)
   hp=max(float(abs(z-mp.mpf(float(u)))) for a,b in zip([E,H,P,V],expected) for z,u in zip(a,b))
   mh=max(mh,hp);mp_count+=1;assert hp<2e-10
 ce=None
 if kind==1:
  mode=int(r[7]);L=float(r[8]);a=np.array([complex(float(r[k]),float(r[k+1])) for k in range(9,17,2)])
  k=2*math.pi*mode;om=omega[0]*L/C;ga=gamma[0]*L/C;er=eps[0];strength0=strength[0];tau=steps*dt*C/L
  M=np.array([[0,-1j*k/er,0,-om/er],[-1j*k,0,0,0],[0,0,0,om],[om*strength0,0,-om,-ga]],complex)
  qexact=expm(M*tau)@a
  hprev=(expm(M*(tau-dt*C/(2*L)))@a)[1]
  phase=np.exp(1j*k*np.arange(n)/n);hphase=np.exp(1j*k*(np.arange(n)+.5)/n)
  ref=np.stack([np.real(qexact[0]*phase),np.real(hprev*hphase),np.real(qexact[2]*phase),np.real(qexact[3]*phase)])
  ce=float(np.sqrt(np.mean((ref-expected)**2)));conv[(round(strength0,5),round(ga,5),mode)].append((n,ce))
 if kind==2:
  # Verify the exact discrete pole/dispersion relation independently and
  # native propagation of both lossless polariton frequency branches.
  mode=int(r[7]);Om=mp.mpf(float(r[8]));a=np.array([complex(float(r[k]),float(r[k+1])) for k in range(9,17,2)])
  dd=mp.mpf(float(omega[0]))*mp.mpf(dt)/2
  ss=mp.mpf(C)*mp.mpf(dt)/mp.mpf(dx)
  chi=mp.mpf(float(strength[0]))*dd**2/(dd**2-mp.tan(Om/2)**2)
  relation=abs(mp.sin(Om/2)**2*(mp.mpf(float(eps[0]))+chi)-ss**2*mp.sin(mp.pi*mode/n)**2)
  max_relation=max(max_relation,float(relation));assert relation<mp.mpf('1e-10')
  phase=np.exp(2j*np.pi*mode*np.arange(n)/n);hp_phase=np.exp(2j*np.pi*mode*(np.arange(n)+.5)/n)
  f=np.exp(-1j*float(Om)*steps)
  ref=np.stack([np.real(a[0]*f*phase),np.real(a[1]*f*np.exp(.5j*float(Om))*hp_phase),np.real(a[2]*f*phase),np.real(a[3]*f*phase)])
  ce=float(np.max(abs(ref-expected)));max_mode=max(max_mode,ce);mode_count+=1;assert ce<2e-10,(i,ce)
 rows.append([i,kind,n,steps,err,ledger,ed,hp,ce])
with open(sys.argv[3],'w') as f:csv.writer(f).writerows(rows)
print(f'fixtures={len(rows)} max_discrete={md:.6g} max_energy={me:.6g} mp_cases={mp_count} max_multiprecision={mh:.6g}')
for k,vals in conv.items():
 rate=[vals[j][1]/vals[j+1][1] for j in range(len(vals)-1)]
 print(k,vals,rate);assert min(rate)>3.6
print(f"discrete_branch_modes={mode_count} max_mode_error={max_mode:.6g} max_dispersion_residual={max_relation:.6g}")
assert len(rows)==84 and mp_count==12 and mode_count==24
