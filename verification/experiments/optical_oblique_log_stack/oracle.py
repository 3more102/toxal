"""100-digit independent unscaled characteristic matrix, exact binary64 s."""
import csv,sys,collections,math
from pathlib import Path
import mpmath as mp
mp.mp.dps=100
p=Path(sys.argv[1])
def f(x):return mp.mpf(float(x))
rows=list(csv.DictReader((p/'summary.csv').open()))
layers=collections.defaultdict(list)
for r in csv.DictReader((p/'layers.csv').open()):layers[int(r['case'])].append(r)
out=[];counts=collections.Counter();underflow=0;maxlog=maxphase=maxr=maxamp=0
for r in rows:
 k=int(r['case']);l=f(r['wavelength']);ni=f(r['incident']);ne=f(r['exit']);s=f(r['s']);te=int(r['pol'])==0
 qi=mp.sqrt(ni**2-s**2);qe=mp.sqrt(ne**2-s**2)
 yi=qi if te else ni**2/qi
 e0=mp.mpc(1) if te else qe;h0=qe if te else ne**2
 E,H=e0,h0
 for a in reversed(layers[k]):
  n=mp.mpc(f(a['nreal']),f(a['nimag']));q=mp.sqrt(n*n-s*s);u=2*mp.pi/l*f(a['width'])
  co,si=mp.cos(q*u),mp.sin(q*u)
  if q:
   Y=q if te else n*n/q
   B,D=-1j*si/Y,-1j*si*Y
  else:
   B,D=(-1j*u,0) if te else (0,-1j*u*n*n)
  E,H=co*E+B*H,D*E+co*H
 den=E+H/yi;rr=(E-H/yi)/den;t=2*e0/den
 R=abs(rr)**2;er=abs(rr-mp.mpc(f(r['rreal']),f(r['rimag'])))
 assert er<mp.mpf('2e-9'),(k,'r',er)
 assert abs(R-f(r['R']))<mp.mpf('2e-9'),(k,'R')
 kind=0 if ne>s else 1 if ne==s else 2
 counts[kind]+=1;assert int(r['exit_kind'])==kind
 el=ep=ea=mp.mpf(0);logT=mp.ninf
 if kind==0:
  logT=2*mp.log(abs(2/den))+mp.log(mp.re(e0*mp.conj(h0))/yi)
  el=abs(logT-f(r['logT']));assert el<mp.mpf('2e-9')*(1+abs(logT)),(k,'logT',el)
  expected=float(mp.exp(logT));actual=float(r['T'])
  assert abs(expected-actual)<2e-9,(k,'T')
  if expected==0 and int(r['baseline_status'])==0 and float(r['baseline_T'])==0:
   assert math.isfinite(float(r['logT']));underflow+=1
 else:
  assert float(r['T'])==0 and float(r['logT'])==-math.inf
 if t:
  assert int(r['defined'])==1
  ea=abs(mp.log(abs(t))-f(r['logE']))
  ep=abs(mp.arg(mp.exp(1j*(mp.arg(t)-f(r['phase'])))))
  assert ea<mp.mpf('2e-9')*(1+abs(mp.log(abs(t)))),(k,'logE',ea)
  assert ep<mp.mpf('2e-9'),(k,'phase',ep)
 else:
  assert int(r['defined'])==0 and float(r['logE'])==-math.inf and float(r['phase'])==0
 maxlog=max(maxlog,float(el));maxphase=max(maxphase,float(ep));maxr=max(maxr,float(er));maxamp=max(maxamp,float(ea))
 out.append([k,kind,float(logT),float(el),float(ep),float(er),float(ea)])
with (p/'independent.csv').open('w') as ff:
 writer=csv.writer(ff);writer.writerow(['case','exit_kind','reference_logT','logT_error','phase_error','reflection_error','logE_error']);writer.writerows(out)
print(len(rows),'cases exit kinds',dict(counts),'propagating underflows',underflow,'max logT error',maxlog,'phase',maxphase,'reflection',maxr,'logE',maxamp)
