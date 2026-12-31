import csv, pathlib, sys, collections, math
import numpy as np
from scipy.linalg import solve, eigh
from scipy.special import betainc
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve
p=pathlib.Path(sys.argv[1])
def read(name):
 d=collections.defaultdict(list)
 for r in csv.DictReader(open(p/name)):d[int(r['id'])].append(r)
 return d
ss=read('summary.csv'); nn=read('nodes.csv');cc=read('cells.csv');oo=read('optical.csv');tt=read('attempts.csv')
L=2.**-20; wave=1.5*L;k0=2*np.pi/wave
def val(r,k):return float(r[k])
def arr(rows,k):return np.array([val(r,k) for r in rows])
def write(name,head,rows):
 with open(p/name,'w',newline='') as f:
  w=csv.writer(f);w.writerow(head);w.writerows(rows)
ores=[];states=[];ledger=[]
for id,(s,) in ss.items():
 o=oo[id]; m=len(o);z=np.r_[arr(o,'left'),float(o[-1]['right'])]
 eps=arr(o,'eps_re')+1j*arr(o,'eps_im')
 A=np.zeros((m+1,m+1),complex);b=np.zeros(m+1,complex)
 for j,h in enumerate(np.diff(z)*k0):
  K=np.array([[1,-1],[-1,1]])/h-eps[j]*h*np.array([[2,1],[1,2]])/6
  A[j:j+2,j:j+2]+=K
 A[0,0]-=1j;A[-1,-1]-=1.35j;b[0]=-2j
 field=solve(A,b);R=abs(field[0]-1)**2;T=1.35*abs(field[-1])**2
 loss=np.diff(z)*k0*eps.imag*(abs(field[:-1])**2+abs(field[1:])**2+(field[:-1].conj()*field[1:]).real)/3
 native=arr(o,'E_left_re')+1j*arr(o,'E_left_im');native=np.r_[native,val(o[-1],'E_right_re')+1j*val(o[-1],'E_right_im')]
 field_err=np.max(abs(native-field));loss_err=np.max(abs(loss-arr(o,'absorption')))
 assert field_err<2e-10 and loss_err<2e-11 and abs(R-val(s,'R'))<2e-10 and abs(T-val(s,'T'))<2e-10
 ores.append([id,R,T,loss.sum(),field_err,loss_err,abs(1-R-T-loss.sum())])
 status=int(s['status']);scenario=int(s['scenario']);flux=val(s,'flux')
 expected={1:3,2:2,3:2,4:0,5:2}.get(scenario,3)
 if status!=expected:raise RuntimeError((id,status,scenario,expected,tt[id]))
 gate={1:[0,4],2:[0],3:[3,3],4:[],5:[1]}.get(scenario,[4])
 assert [int(a['status']) for a in tt[id]]==gate
 if status==0:
  assert not tt[id] and np.isnan(arr(nn[id],'rise')).all();continue
 nrows=nn[id];c=cc[id];x=np.column_stack([arr(nrows,k) for k in ('x','y','z')]);fixed=arr(nrows,'fixed').astype(bool);N=len(x)
 Aij=[];I=[];J=[];b=np.zeros(N);b_native=np.zeros(N);qn=arr(c,'q');qerrors=[];generated=0.
 for i,r in enumerate(c):
  e=np.array([int(r[k]) for k in ('i','j','k','l')]);v=x[e];zz=v[:,2]/L;zmin=zz.min();zmax=zz.max()
  # Uniform barycentric coordinates: the mass above the lower z plane
  # is beta-distributed, with shape = number of upper/lower vertices.
  upper=np.sum(zz==zmax);assert upper in (1,2,3) and np.all((zz==zmin)|(zz==zmax))
  C=betainc(upper,4-upper,np.clip((z/L-zmin)/(zmax-zmin),0,1))
  frac=np.diff(C)
  q=flux*np.dot(loss/np.diff(z),frac)
  qerrors.append(abs(q-qn[i]));M=np.c_[np.ones(4),v/L];G=np.linalg.inv(M)[1:,:]/L
  vol=abs(np.linalg.det((v[1:]-v[0])/L))*L**3/6
  K=val(r,'conductivity')*vol*(G.T@G);I.extend(np.repeat(e,4));J.extend(np.tile(e,4));Aij.extend(K.ravel())
  b[e]+=q*vol/4;b_native[e]+=qn[i]*vol/4;generated+=q*vol
 A=coo_matrix((Aij,(I,J)),shape=(N,N)).tocsr();Af=A[~fixed][:,~fixed]
 ref=np.zeros(N);ref[~fixed]=spsolve(Af,b[~fixed]);native_ref=np.zeros(N);native_ref[~fixed]=spsolve(Af,b_native[~fixed]);
 min_eig=eigh(Af.toarray(),subset_by_index=[0,0],eigvals_only=True)[0]
 assert np.max(qerrors)/max(np.max(abs(qn)),1.)<1e-10
 incident=flux*L**2
 assert abs(generated-incident*loss.sum())<=max(1e-18,1e-9*incident)
 assert abs(generated-val(s,'integrated_deposition'))<=max(1e-18,1e-9*incident)
 trial=arr(nrows,'rise')
 if status==3:
  assert np.isfinite(trial).all() and np.all(trial[fixed]==0)
  er=np.linalg.norm(trial-native_ref);er2=np.linalg.norm(trial-ref);r=A@trial-b_native
  a=tt[id][-1];bound=val(a,'l2_upper')
  assert int(a['status'])==4 and int(a['cert_status'])==0 and val(a,'coercivity')<=min_eig*(1+1e-12)
  de=trial-native_ref;energy=np.sqrt(max(0.,de@(A@de)))
  assert er<=bound+1e-13 and np.linalg.norm(r[~fixed])<=val(a,'residual_upper')+1e-20
  assert energy<=val(a,'energy_upper')+1e-15
  states.append([id,N,len(c),np.max(trial),np.max(ref),np.max(abs(trial-ref)),er,er2,bound,min_eig,val(a,'coercivity'),np.linalg.norm(r[~fixed]),energy,val(a,'energy_upper')])
  ledger.append([id,generated,incident*loss.sum(),abs(generated-val(s,'absorbed')),max(qerrors),-r[fixed].sum(),val(a,'constraint'),abs(-r[fixed].sum()-val(a,'constraint'))])
 else:assert np.isnan(trial).all()
write('oracle-optical.csv',['id','R','T','A','max_field_error','max_absorption_error','balance'],ores)
write('oracle-thermal.csv',['id','nodes','cells','peak_native','peak_reference','max_combined_error','l2_native_rhs','l2_independent_rhs','certified_bound','exact_discrete_min_eigenvalue','cert_lower','independent_residual','independent_energy_error','energy_upper'],states)
write('oracle-ledger.csv',['id','source_W','optical_absorbed_W','source_difference_W','max_density_error_W_m3','constraint_reference_W','constraint_native_W','constraint_difference_W'],ledger)
print(f'{len(ores)} independently assembled optical problems, {len(states)} qualified heat fields and bounded errors, {len(ores)-len(states)} rejected no-field paths')
# Independent continuous transfer-matrix and 1D Green integral.
from scipy.integrate import quad
def analytic(loss):
 K=k0*L
 def propagator(e,t):
  k=K*np.sqrt(e)
  return np.array([[np.cos(k*t),np.sin(k*t)/k],[-k*np.sin(k*t),np.cos(k*t)]])
 a=2.25+0j; b=3.24+1j*loss
 P=propagator(b,.5)@propagator(a,.5)
 exitrow=np.array([-1j*K*1.35,1.])
 xplus=np.array([1.,1j*K]);xminus=np.array([1.,-1j*K])
 r=-(exitrow@P@xplus)/(exitrow@P@xminus);x0=xplus+r*xminus
 E1=P@x0;R=abs(r)**2;T=1.35*abs(E1[0])**2
 mid=propagator(a,.5)@x0
 def q(t):
  if t<=.5:return 0.
  E=(propagator(b,t-.5)@mid)[0]
  return k0*loss*abs(E)**2
 return R,T,1-R-T,q
cont=[]
for id,(s,) in ss.items():
 if int(s['scenario']) or int(s['status'])!=3:continue
 R,T,A,q=analytic(val(s,'loss'));ae=abs(A-val(s,'A'))
 assert ae<.01
 nrows=nn[id]
 if int(s['hetero']):
  cont.append([id,int(s['n']),int(s['opt']),R,T,A,ae,'nan','nan'])
  continue
 flux=val(s,'flux');k=1.7
 def u(t):
  left=quad(lambda y:y*q(y),.5,t,epsabs=1e-8,epsrel=1e-10)[0] if t>.5 else 0.
  right=quad(lambda y:(1-y)*q(y),max(.5,t),1.,epsabs=1e-8,epsrel=1e-10)[0]
  return flux*L**2/k*((1-t)*left+t*right)
 z=arr(nrows,'z')/L; vals={t:u(t) for t in set(z)};ref=np.array([vals[t] for t in z]);native=arr(nrows,'rise')
 cont.append([id,int(s['n']),int(s['opt']),R,T,A,ae,np.max(abs(native-ref)),np.sqrt(np.mean((native-ref)**2))])
write('oracle-continuum.csv',['id','n','opt','R_exact','T_exact','A_exact','optical_abs_error','homogeneous_heat_max_K','homogeneous_heat_rms_K'],cont)
