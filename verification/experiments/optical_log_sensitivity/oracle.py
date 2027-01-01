"""100-digit unscaled analytical matrix derivatives, plus mpmath.diff controls."""
import csv,sys,collections,math
from pathlib import Path
import mpmath as mp
mp.mp.dps=100
p=Path(sys.argv[1])
def f(x):return mp.mpf(float(x))
rows=list(csv.DictReader((p/'summary.csv').open()))
layers=collections.defaultdict(list)
for r in csv.DictReader((p/'layers.csv').open()):layers[int(r['case'])].append(r)
out=[];maxlog=maxphase=maxr=maxR=maxfd=maxold=0;opaque=lost=controls=0
for r in rows:
 k=int(r['case']);selected=int(r['selected']);l=f(r['wavelength']);ni=f(r['incident']);ne=f(r['exit'])
 data=[(mp.mpc(f(a['nreal']),f(a['nimag'])),2*mp.pi/l*f(a['width'])) for a in layers[k]]
 def calculate(offset=0,derivative=True):
  E,H=mp.mpc(1),mp.mpc(ne);Ep,Hp=mp.mpc(0),mp.mpc(0)
  for j in reversed(range(len(data))):
   n,u=data[j];u+=offset if selected==j else 0
   delta=n*u;co,si=mp.cos(delta),mp.sin(delta)
   B,D=-1j*si/n,-1j*n*si
   nextE,nextH=co*E+B*H,D*E+co*H
   if derivative:
    nextEp,nextHp=co*Ep+B*Hp,D*Ep+co*Hp
    if selected==j:
     Cp,Bp,Dp=-n*si,-1j*co,-1j*n*n*co
     nextEp+=Cp*E+Bp*H;nextHp+=Dp*E+Cp*H
    Ep,Hp=nextEp,nextHp
   E,H=nextE,nextH
  den=E+H/ni;rr=(E-H/ni)/den;t=2/den
  if not derivative:return rr,t
  denp=Ep+Hp/ni;rp=(Ep-Hp/ni-rr*denp)/den
  q=-denp/den
  return rr,t,rp,2*mp.re(mp.conj(rr)*rp),2*mp.re(q),mp.im(q)
 rr,t,rp,Rp,logTp,phasep=calculate()
 er=abs(rp-mp.mpc(f(r['rp_real']),f(r['rp_imag'])))
 eR=abs(Rp-f(r['Rp']));el=abs(logTp-f(r['logTp']));ep=abs(phasep-f(r['phasep']))
 for err,ref,key in [(er,abs(rp),'rp'),(eR,abs(Rp),'Rp'),(el,abs(logTp),'logTp'),(ep,abs(phasep),'phasep')]:
  assert err<mp.mpf('2e-9')*(1+ref),(k,key,err,ref)
 # Independent high-precision numerical derivative for a representative
 # short subset across all families; differentiates unscaled primal only.
 if k%11==0:
  rp_fd=mp.diff(lambda d:calculate(d,False)[0],0)
  log_fd=mp.diff(lambda d:2*mp.log(abs(calculate(d,False)[1])),0)
  assert abs(rp_fd-rp)<mp.mpf('1e-65')*(1+abs(rp)),(k,'mp.diff rp')
  assert abs(log_fd-logTp)<mp.mpf('1e-65')*(1+abs(logTp)),(k,'mp.diff log')
  controls+=1
 fd=abs(logTp-f(r['fd_logTp']));maxfd=max(maxfd,float(fd))
 if int(r['legacy_fd_available']):maxold=max(maxold,float(abs(logTp-f(r['legacy_fd_logTp']))))
 else:lost+=1
 if float(r['nominal_T'])==0:
  assert math.isfinite(float(r['logTp']));opaque+=1
 maxlog=max(maxlog,float(el));maxphase=max(maxphase,float(ep));maxr=max(maxr,float(er));maxR=max(maxR,float(eR))
 out.append([k,r['kind'],float(logTp),float(phasep),float(el),float(ep),float(er),float(eR),float(fd)])
with (p/'independent.csv').open('w') as ff:
 writer=csv.writer(ff);writer.writerow(['case','kind','reference_logTp','reference_phasep','logTp_error','phasep_error','reflection_derivative_error','reflectance_derivative_error','log_fd_error']);writer.writerows(out)
print(len(rows),'cases',controls,'independent mp.diff controls',opaque,'nominal power underflows',lost,'legacy FD unavailable',maxlog,'max logTp error',maxphase,'phase slope',maxr,'r slope',maxR,'R slope',maxfd,'binary64 log FD max error',maxold,'legacy FD max error')
