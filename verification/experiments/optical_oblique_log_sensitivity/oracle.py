"""100-digit unscaled characteristic matrix analytic and mp.diff derivative replay."""
import csv,sys,collections,math
from pathlib import Path
import mpmath as mp
mp.mp.dps=100
p=Path(sys.argv[1])
def f(x):return mp.mpf(float(x))
rows=list(csv.DictReader((p/'summary.csv').open()))
layers=collections.defaultdict(list)
for r in csv.DictReader((p/'layers.csv').open()):layers[int(r['case'])].append(r)
out=[];counts=collections.Counter();maxlog=maxphase=maxr=maxR=maxE=maxfd=0;under=controls=unavailable=0
for r in rows:
 k=int(r['case']);selected=int(r['selected']);l=f(r['wavelength']);ni=f(r['incident']);ne=f(r['exit']);s=f(r['s']);te=int(r['pol'])==0
 qi=mp.sqrt(ni**2-s**2);qe=mp.sqrt(ne**2-s**2);yi=qi if te else ni**2/qi
 e0,h0=(mp.mpc(1),qe) if te else (qe,mp.mpc(ne**2))
 kind=0 if ne>s else 1 if ne==s else 2;counts[kind]+=1
 data=[(mp.mpc(f(a['nreal']),f(a['nimag'])),2*mp.pi/l*f(a['width'])) for a in layers[k]]
 def calculate(offset=0,derivative=True):
  E,H=e0,h0;Ep=Hp=mp.mpc(0)
  for j in reversed(range(len(data))):
   n,u=data[j];u+=offset if j==selected else 0
   q=mp.sqrt(n*n-s*s);c,si=mp.cos(q*u),mp.sin(q*u)
   if q:
    Y=q if te else n*n/q;B,D=-1j*si/Y,-1j*si*Y;Bp,Dp=-1j*q*c/Y,-1j*q*c*Y
   else:B,D=(-1j*u,0) if te else (0,-1j*n*n*u);Bp,Dp=(-1j,0) if te else (0,-1j*n*n)
   ee,hh=c*E+B*H,D*E+c*H
   if derivative:
    eep,hhp=c*Ep+B*Hp,D*Ep+c*Hp
    if j==selected:
     Cp=-q*si;eep+=Cp*E+Bp*H;hhp+=Dp*E+Cp*H
    Ep,Hp=eep,hhp
   E,H=ee,hh
  den=E+H/yi;rr=(E-H/yi)/den;t=2/den
  if not derivative:return rr,t
  denp=Ep+Hp/yi;rp=(Ep-Hp/yi-rr*denp)/den
  q=-denp/den
  return rr,t,rp,2*mp.re(mp.conj(rr)*rp),q
 rr,t,rp,Rp,d=calculate()
 assert int(r['exit_kind'])==kind and bool(int(r['power_defined']))==(kind==0) and bool(int(r['phase_defined']))==bool(e0)
 er=abs(rp-mp.mpc(f(r['rp_real']),f(r['rp_imag'])));eR=abs(Rp-f(r['Rp']))
 assert er<mp.mpf('2e-8')*(1+abs(rp)),(k,'rp',er)
 assert eR<mp.mpf('2e-8')*(1+abs(Rp)),(k,'Rp',eR)
 el=ea=ep=mp.mpf(0);fd=0.
 if kind==0:
  logTp=2*mp.re(d);el=abs(logTp-f(r['logTp']));fd=float(abs(logTp-f(r['fd_logTp'])))
  assert el<mp.mpf('2e-8')*(1+abs(logTp)),(k,'logTp',el)
  if float(r['nominal_T'])==0:under+=1
 else:assert float(r['logTp'])==0;unavailable+=1
 if e0:
  ea=abs(mp.re(d)-f(r['logEp']));ep=abs(mp.im(d)-f(r['phasep']))
  assert ea<mp.mpf('2e-8')*(1+abs(mp.re(d))) and ep<mp.mpf('2e-8')*(1+abs(mp.im(d))),(k,'logE/phase',ea,ep)
 else:assert float(r['logEp'])==float(r['phasep'])==0
 if k%17==0:
  rp_fd=mp.diff(lambda h:calculate(h,False)[0],0)
  ld=mp.diff(lambda h:calculate(h,False)[1],0)/t
  assert abs(rp_fd-rp)<mp.mpf('1e-45')*(1+abs(rp)),(k,'mp.diff rp')
  assert abs(ld-d)<mp.mpf('1e-45')*(1+abs(d)),(k,'mp.diff log state')
  controls+=1
 maxlog=max(maxlog,float(el));maxE=max(maxE,float(ea));maxphase=max(maxphase,float(ep));maxr=max(maxr,float(er));maxR=max(maxR,float(eR));maxfd=max(maxfd,fd)
 out.append([k,kind,float(el),float(ea),float(ep),float(er),float(eR),fd])
with (p/'independent.csv').open('w') as ff:
 writer=csv.writer(ff);writer.writerow(['case','exit_kind','logTp_error','logEp_error','phasep_error','rp_error','Rp_error','fd_logTp_error']);writer.writerows(out)
print(len(rows),'cases',dict(counts),'exit types',controls,'mp.diff controls',under,'propagating power underflows',unavailable,'undefined log flux derivatives',maxlog,'logTp error',maxE,'logEp',maxphase,'phase',maxr,'rp',maxR,'Rp',maxfd,'fixed-step FD max logTp error')
