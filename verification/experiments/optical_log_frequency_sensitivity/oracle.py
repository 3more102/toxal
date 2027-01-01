"""Independent 100-digit unscaled characteristic derivatives and mp.diff."""
import csv,sys,collections
from pathlib import Path
import mpmath as mp
mp.mp.dps=100
p=Path(sys.argv[1])
def f(x):return mp.mpf(float(x))
rows=list(csv.DictReader((p/'summary.csv').open()))
layers=collections.defaultdict(list)
for r in csv.DictReader((p/'layers.csv').open()):layers[int(r['case'])].append(r)
out=[];maxlog=maxphase=maxr=maxR=maxfd=0;under=controls=fdcount=0
for r in rows:
 k=int(r['case']);l=f(r['wavelength']);ni=f(r['incident']);ne=f(r['exit'])
 data=[(mp.mpc(f(a['nreal']),f(a['nimag'])),2*mp.pi/l*f(a['width']),mp.mpc(f(a['dnreal']),f(a['dnimag']))) for a in layers[k]]
 def calculate(eta=0,derivative=True):
  E,H=mp.mpc(1),mp.mpc(ne);Ep=Hp=mp.mpc(0)
  for n,u,dn in reversed(data):
   n+=eta*dn;u*=mp.exp(eta);delta=n*u;co,si=mp.cos(delta),mp.sin(delta)
   B,D=-1j*si/n,-1j*n*si
   ee,hh=co*E+B*H,D*E+co*H
   if derivative:
    ddelta=(n+dn)*u;Cp=-si*ddelta
    Bp=-1j*(co*ddelta/n-si*dn/(n*n));Dp=-1j*(dn*si+n*co*ddelta)
    Ep,Hp=co*Ep+B*Hp+Cp*E+Bp*H,D*Ep+co*Hp+Dp*E+Cp*H
   E,H=ee,hh
  den=E+H/ni;rr=(E-H/ni)/den;t=2/den
  if not derivative:return rr,t
  denp=Ep+Hp/ni;rp=(Ep-Hp/ni-rr*denp)/den;q=-denp/den
  return rr,t,rp,2*mp.re(mp.conj(rr)*rp),2*mp.re(q),mp.im(q)
 rr,t,rp,Rp,logTp,phasep=calculate()
 er=abs(rp-mp.mpc(f(r['rp_real']),f(r['rp_imag'])));eR=abs(Rp-f(r['Rp']));el=abs(logTp-f(r['logTp']));ep=abs(phasep-f(r['phasep']))
 for err,ref,key in [(er,abs(rp),'rp'),(eR,abs(Rp),'Rp'),(el,abs(logTp),'logTp'),(ep,abs(phasep),'phasep')]:
  assert err<mp.mpf('2e-8')*(1+ref),(k,key,err,ref)
 if k%13==0:
  rp_fd=mp.diff(lambda h:calculate(h,False)[0],0)
  d=mp.diff(lambda h:calculate(h,False)[1],0)/t
  assert abs(rp_fd-rp)<mp.mpf('1e-55')*(1+abs(rp)),(k,'mp.diff rp')
  assert abs(2*mp.re(d)-logTp)<mp.mpf('1e-55')*(1+abs(logTp)),(k,'mp.diff log')
  controls+=1
 fd=0.
 if int(r['fd_valid']):fd=float(abs(logTp-f(r['fd_logTp'])));fdcount+=1
 if float(r['nominal_T'])==0:under+=1
 maxlog=max(maxlog,float(el));maxphase=max(maxphase,float(ep));maxr=max(maxr,float(er));maxR=max(maxR,float(eR));maxfd=max(maxfd,fd)
 out.append([k,r['kind'],float(logTp),float(phasep),float(el),float(ep),float(er),float(eR),fd])
with (p/'independent.csv').open('w') as ff:
 wr=csv.writer(ff);wr.writerow(['case','kind','reference_logTp','reference_phasep','logTp_error','phasep_error','rp_error','Rp_error','fd_logTp_error']);wr.writerows(out)
print(len(rows),'cases',controls,'mp.diff controls',under,'nominal underflows',maxlog,'max logTp error',maxphase,'phase error',maxr,'rp error',maxR,'Rp error',fdcount,'diagnostic central FD cases',maxfd,'FD max error')
