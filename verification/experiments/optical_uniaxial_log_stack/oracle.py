"""Independent 100-digit unscaled extraordinary/ordinary characteristic matrices."""
import csv,sys,collections,math
from pathlib import Path
import mpmath as mp
mp.mp.dps=100
p=Path(sys.argv[1])
def f(x):return mp.mpf(float(x))
rows=list(csv.DictReader((p/'summary.csv').open()))
layers=collections.defaultdict(list)
for r in csv.DictReader((p/'layers.csv').open()):layers[int(r['case'])].append(r)
out=[];counts=collections.Counter();maxlog=maxE=maxphase=maxr=maxiso=0;under=negative_branch=0;iso_count=0
for r in rows:
 k=int(r['case']);l=f(r['wavelength']);ni=f(r['incident']);ne=f(r['exit']);s=f(r['s']);te=int(r['pol'])==0
 qi=mp.sqrt(ni**2-s**2);qe=mp.sqrt(ne**2-s**2);yi=qi if te else ni**2/qi
 e0,h0=(mp.mpc(1),qe) if te else (qe,mp.mpc(ne**2))
 E,H=e0,h0
 for a in reversed(layers[k]):
  et=mp.mpc(f(a['etreal']),f(a['etimag']));ez=mp.mpc(f(a['ezreal']),f(a['ezimag']))
  # Independent dispersion form, unscaled matrices. Sign of q cancels
  # in cos / sin times admittance and need not follow native branch.
  q2=et-s*s if te else et-et*s*s/ez
  q=mp.sqrt(q2);u=2*mp.pi/l*f(a['width'])
  if not te and mp.im(q2)<0:negative_branch+=1
  c,si=mp.cos(q*u),mp.sin(q*u)
  if q:
   Y=q if te else et/q;B,D=-1j*si/Y,-1j*si*Y
  else:B,D=(-1j*u,0) if te else (0,-1j*et*u)
  E,H=c*E+B*H,D*E+c*H
 den=E+H/yi;rr=(E-H/yi)/den;t=2*e0/den
 kind=0 if ne>s else 1 if ne==s else 2;counts[kind]+=1
 assert int(r['exit_kind'])==kind and int(r['defined'])==bool(e0)
 er=abs(rr-mp.mpc(f(r['Rreal']),f(r['Rimag'])))
 assert er<mp.mpf('2e-8'),(k,'reflection',er)
 assert abs(abs(rr)**2-f(r['R']))<mp.mpf('2e-8')
 logT=mp.ninf;el=ea=ep=mp.mpf(0)
 if kind==0:
  logT=2*mp.log(abs(2/den))+mp.log(mp.re(e0*mp.conj(h0))/yi)
  el=abs(logT-f(r['logT']));assert el<mp.mpf('2e-8')*(1+abs(logT)),(k,'logT',el)
  if float(mp.exp(logT))==0:assert float(r['T'])==0;under+=1
 else:assert float(r['logT'])==-math.inf and float(r['T'])==0
 if e0:
  ea=abs(mp.log(abs(t))-f(r['logE']));ep=abs(mp.arg(mp.exp(1j*(mp.arg(t)-f(r['phase'])))))
  assert ea<mp.mpf('2e-8')*(1+abs(mp.log(abs(t)))) and ep<mp.mpf('2e-8'),(k,'logE/phase',ea,ep)
 else:assert float(r['logE'])==-math.inf and float(r['phase'])==0
 if int(r['iso_valid']):
  iso_count+=1
  if kind==0:maxiso=max(maxiso,abs(float(r['iso_logT'])-float(r['logT'])))
 maxlog=max(maxlog,float(el));maxE=max(maxE,float(ea));maxphase=max(maxphase,float(ep));maxr=max(maxr,float(er))
 out.append([k,kind,float(logT),float(el),float(ea),float(ep),float(er)])
with (p/'independent.csv').open('w') as ff:
 wr=csv.writer(ff);wr.writerow(['case','exit_kind','reference_logT','logT_error','logE_error','phase_error','reflection_error']);wr.writerows(out)
print(len(rows),'cases',dict(counts),'exit types',under,'propagating underflows',negative_branch,'extraordinary q² negative-imag layer occurrences',iso_count,'isotropic controls',maxiso,'isotropic max log discrepancy',maxlog,'logT error',maxE,'logE',maxphase,'phase',maxr,'reflection')
