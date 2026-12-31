"""Independent continuous uniform oscillator and simultaneous discrete midpoint reference."""
import csv,sys
import numpy as np
from scipy.linalg import expm
from scipy.optimize import least_squares
rows=[];checks=0
for r in csv.DictReader(open(sys.argv[1])):
 vals=lambda prefix:np.array([float(r[prefix+x]) for x in ('eps','delta','omega','gamma')])
 truth,fit=vals('truth_'),vals('fit_');steps=int(r['steps']);dt=float(r['dt']);e,d,o,g=fit
 fs=(.5+2*np.arange(65)/64)*1e14
 def eps(x):
  q=fs/x[2];return x[0]+x[1]/(1-q*q-1j*x[3]/x[2]*q)
 target=eps(truth)
 if int(r['noisy']): target+=.002*np.sin(1.7*np.arange(65))+1j*.001*np.cos(2.1*np.arange(65))
 def residual(z):
  p=np.exp(z)*np.array([1,1,1e14,1e14]);v=eps(p)-target;return np.r_[v.real,v.imag]
 ref=least_squares(residual,np.log([2.,.5,1.25,.25]),bounds=(np.log([.5,.01,.8,.01]),np.log([6.,4.,2.,.8])),xtol=1e-13,ftol=1e-13,gtol=1e-13)
 refparams=np.exp(ref.x)*[1,1,1e14,1e14];p_error=float(np.max(np.abs(fit-refparams)/refparams));assert p_error<1e-7
 # Uniform E/P/V, no curl; independent jointly solved midpoint system.
 x=np.zeros(3);a=o*dt/2;b=g*dt/2
 A=np.array([[e,1,0],[0,1,-a],[-a*d,a,1+b]])
 for k in range(steps):
  E,P,V=x;src=1e13*dt*np.sin(1.1e14*(k+.5)*dt)
  x=np.linalg.solve(A,np.array([e*E+P+src,P+a*V,(1-b)*V+a*d*E-a*P]));checks+=3
 observed=np.array([float(r[v]) for v in ('E','P','V')]);err=float(np.max(np.abs(observed-x)));assert err<1e-11
 def exact(p):
  e,d,o,g=p;o/=1e14;g/=1e14
  B=np.array([[0,0,-o/e,.1/e,0],[0,0,o,0,0],[o*d,-o,-g,0,0],[0,0,0,0,1.1],[0,0,0,-1.1,0]])
  return (expm(B*(steps*dt*1e14))@np.array([0,0,0,0,1]))[:3]
 cont=float(np.linalg.norm(observed-exact(fit)));param=float(np.linalg.norm(exact(truth)-exact(fit)))
 assert float(r['field_defect'])<1e-10 and float(r['material_defect'])<1e-10
 rows.append((int(r['case']),int(r['noisy']),steps,p_error,err,cont,param,float(r['field_defect']),float(r['material_defect'])))
for i in set(x[0] for x in rows):
 z=[x[5] for x in rows if x[0]==i];assert all(2.5<a/b<5.5 for a,b in zip(z,z[1:]))
with open(sys.argv[2],'w',newline='') as f:
 w=csv.writer(f);w.writerow(('case','noisy','steps','relative_fit_parameter_vs_scipy','discrete_state_max_error','continuum_time_error','model_fit_continuum_change','field_defect','material_defect'));w.writerows(rows)
print(f'{len(rows)} native fit-to-drive coupled cases; {checks} independently re-solved midpoint state components; distinct time and material fit errors')
