"""Independent arbitrary-precision unscaled characteristic-matrix replay."""
import csv,sys,collections,math
from pathlib import Path
import mpmath as mp
mp.mp.dps=100
p=Path(sys.argv[1])
def f(x):return mp.mpf(float(x)) # exact represented binary64 input
rows=list(csv.DictReader((p/'summary.csv').open()))
layers=collections.defaultdict(list)
for r in csv.DictReader((p/'layers.csv').open()):layers[int(r['case'])].append(r)
out=[];underflow=0;maxlog=maxphase=maxr=0
for r in rows:
 k=int(r['case']);l=f(r['wavelength']);ni=f(r['incident']);ne=f(r['exit'])
 # Direct unscaled backward transfer in E,H state. Arbitrary exponent
 # arithmetic retains enormous cos/sin terms; no native scaling or log recursion.
 E=mp.mpc(1);H=mp.mpc(ne)
 for a in reversed(layers[k]):
  n=mp.mpc(f(a['nreal']),f(a['nimag']));d=2*mp.pi/l*f(a['width'])*n
  co,si=mp.cos(d),mp.sin(d)
  E,H=co*E-1j*si/n*H,-1j*n*si*E+co*H
 den=E+H/ni;rr=(E-H/ni)/den;t=2/den
 logT=2*mp.log(abs(t))+mp.log(ne/ni);phase=mp.arg(t)
 R=abs(rr)**2
 er=abs(rr-mp.mpc(f(r['rreal']),f(r['rimag'])))
 el=abs(logT-f(r['logT']));ep=abs(mp.arg(mp.exp(1j*(phase-f(r['phase'])))))
 assert er<mp.mpf('2e-9'),(k,'r',er)
 assert el<mp.mpf('2e-9')*(1+abs(logT)),(k,'log',el)
 assert ep<mp.mpf('2e-9'),(k,'phase',ep)
 assert abs(R-f(r['R']))<mp.mpf('2e-9'),(k,'power')
 expected=float(mp.exp(logT));observed=float(r['T'])
 assert abs(expected-observed)<2e-9 or (expected>0 and abs(expected-observed)/expected<2e-9)
 if int(r['baseline_status'])==0 and float(r['baseline_T'])==0 and expected==0:
  assert math.isfinite(float(r['logT']));underflow+=1
 maxlog=max(maxlog,float(el));maxphase=max(maxphase,float(ep));maxr=max(maxr,float(er))
 out.append([k,r['kind'],float(logT),float(el),float(ep),float(er),expected])
with (p/'independent.csv').open('w') as ff:
 writer=csv.writer(ff);writer.writerow(['case','kind','reference_logT','log_error','phase_error','reflection_error','reference_T']);writer.writerows(out)
# Power reciprocity across deliberately reversed asymmetric stacks.
for i in range(len(rows)-1):
 if int(rows[i]['kind'])==5:
  assert int(rows[i+1]['kind'])==6
  assert abs(float(rows[i]['logT'])-float(rows[i+1]['logT']))<1e-9
print(len(rows),'cases',underflow,'baseline underflow retained finite logT',maxlog,'max log error',maxphase,'phase error',maxr,'reflection error')
