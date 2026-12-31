import csv,sys,math
from pathlib import Path
import mpmath as mp
import numpy as np
from scipy.linalg import expm
mp.mp.dps=70
p=Path(sys.argv[1])
def table(name):
 with (p/(name+'.csv')).open() as f:return [{k:float(v) for k,v in x.items()} for x in csv.DictReader(f)]
props={(int(r['case']),int(r['steps'])):r for r in table('propagator')}
rows=[];maxstate=maxstep=maxmid=maxenvelope=maxcomp=maxround=0
for r in table('states'):
 c,steps=int(r['case']),int(r['steps']);q=props[c,steps]
 eps,delta,omega,gamma,dt,E,P,v=[mp.mpf(r[k]) for k in ['eps','delta','omega','gamma','dt','E0','P0','v0']]
 alpha=1+delta/eps;root=mp.sqrt(alpha);D=eps*E+P;peq=delta*D/(eps+delta)
 z=root*(P-peq);initial=mp.matrix([z,v])
 A=mp.matrix([[0,omega*root],[-omega*root,-gamma]])*dt
 T=mp.expm(A);exact=mp.expm(A*steps)*initial
 mid=(mp.eye(2)-A/2)**-1*(mp.eye(2)+A/2)
 m=mid**steps*initial
 def state(y):
  P=peq+y[0]/root
  return np.array([float((D-P)/eps),float(P),float(y[1])])
 ex=state(exact);mi=state(m)
 observed=np.array([r[k] for k in ['exact_E','exact_P','exact_v']])
 midobs=np.array([r[k] for k in ['mid_E','mid_P','mid_v']])
 one=np.array([r[k] for k in ['one_E','one_P','one_v']])
 err=float(np.max(abs(observed-ex)));miderr=float(np.max(abs(midobs-mi)));comp=float(np.max(abs(one-ex)))
 assert err<3e-12 and comp<3e-12 and miderr<1e-10,(c,steps,err,comp,miderr)
 maxstate=max(maxstate,err);maxmid=max(maxmid,miderr);maxcomp=max(maxcomp,comp)
 mat=np.array([[float(T[i,j]) for j in range(2)] for i in range(2)])
 actual=np.array([[q['p11'],q['p12']],[q['p21'],q['p22']]])
 deltaT=np.max(abs(mat-actual));maxstep=max(maxstep,deltaT);assert deltaT<3e-13
 # Cross-check independent SciPy exponential for nonextreme moderate norms.
 if np.max(np.abs(np.array(A.tolist(),float)))<1000:assert np.max(abs(expm(np.array(A.tolist(),float))-mat))<2e-12
 # Matrix singular values independently from high precision symmetric Gram.
 G=T.T*T
 values=mp.eigsy(G,eigvals_only=True)
 maxi=float(values[1]);mini=float(values[0])
 diff=max(abs(q['maximum']-maxi),abs(q['minimum']-mini))
 maxenvelope=max(maxenvelope,diff);assert diff<3e-13 and q['pass'] and r['exact_envelope']
 assert q['maximum']<=1+1e-13 and q['minimum']>=0
 # separate returned state energy vs internal energy; ratio actual returned
 # compared to high precision trajectory (including cancellation).
 er=float((exact[0]**2+exact[1]**2)/(initial[0]**2+initial[1]**2))
 mr=float((m[0]**2+m[1]**2)/(initial[0]**2+initial[1]**2))
 assert abs(er-r['exact_energy_ratio'])<3e-12 and abs(mr-r['mid_energy_ratio'])<1e-10
 maxround=max(maxround,q['returned_error'])
 # Midpoint's error against actual continuous trajectory, not discrete ref.
 ce=float(np.linalg.norm(midobs-ex))
 assert r['mid_energy_defect']<1e-12
 rows.append([c,steps,float(abs(A[0,1])),float(abs(A[1,1])),err,miderr,comp,deltaT,diff,ce,er,mr,q['maximum'],q['minimum'],float(np.linalg.norm(observed-ex))])
for c in range(8):
 x=[r for r in rows if r[0]==c]
 assert len(x)==5
with (p/'independent.csv').open('w') as f:
 w=csv.writer(f);w.writerow(['case','steps','omega_eff_dt','gamma_dt','exact_continuum_error','midpoint_discrete_reference_error','one_shot_continuum_error','propagator_error','energy_envelope_error','midpoint_continuum_error','exact_energy_ratio','midpoint_energy_ratio','max_energy_factor','min_energy_factor','exact_continuum_l2_error']);w.writerows(rows)
print('40 independent 70-digit expm+midpoint references','max exact state error',maxstate,'max midpoint discrete error',maxmid,'max one-shot exact error',maxcomp,'max propagator delta',maxstep,'max energy envelope delta',maxenvelope,'max returned energy rounding',maxround)
