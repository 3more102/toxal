"""Independent arbitrary exponent, 100-digit unscaled complex cell trace/root."""
import csv,sys,collections,math
from pathlib import Path
import mpmath as mp
mp.mp.dps=100
p=Path(sys.argv[1])
def f(x):return mp.mpf(float(x))
rows=list(csv.DictReader((p/'summary.csv').open()))
layers=collections.defaultdict(list)
for r in csv.DictReader((p/'layers.csv').open()):layers[int(r['case'])].append(r)
out=[];counts=collections.Counter();maxlog=maxarg=maxatten=maxphase=0;overflow=0
for r in rows:
 k=int(r['case']);l=f(r['wavelength'])
 M=mp.eye(2);lossy=False;period=mp.mpf(0)
 for a in layers[k]:
  n=mp.mpc(f(a['nreal']),f(a['nimag']));width=f(a['width']);period+=width
  if width and n.real and n.imag:lossy=True
  delta=2*mp.pi/l*n*width;co,si=mp.cos(delta),mp.sin(delta)
  # Unscaled E/H characteristic matrix, no native scaling or reciprocal root.
  M=M*mp.matrix([[co,-1j*si/n],[-1j*n*si,co]])
 D=(M[0,0]+M[1,1])/2;ld=mp.log(abs(D));arg=mp.arg(D)
 status=int(r['status']);counts[status]+=1
 assert abs(period-f(r['period']))<mp.mpf('1e-14')*period
 el=ep=er=ea=mp.mpf(0)
 if status in (0,1,2,4):
  el=abs(ld-f(r['logD']));ep=abs(mp.arg(mp.exp(1j*(arg-f(r['argD'])))))
  # Near-edge trace cancellation may reduce phase resolution; accepted
  # trace diagnostic allows up to 1e-8 relative uncertainty.
  assert el<mp.mpf('2e-8')*(1+abs(ld)) and ep<mp.mpf('2e-8'),(k,'trace',el,ep)
 if status in (0,1):
  assert int(r['branch_present'])==1
  if lossy:
   assert status==0
   root=mp.acosh(D);att=mp.re(root);phase=-mp.im(root)
  elif abs(mp.re(D))>1:
   assert status==0
   att=mp.acosh(abs(mp.re(D)));phase=mp.pi if mp.re(D)<0 else 0
  else:
   assert status==1
   att=0;phase=mp.acos(mp.re(D))
  ea=abs(att-f(r['atten']));er=abs(mp.arg(mp.exp(1j*(phase-f(r['phase'])))))
  assert ea<mp.mpf('2e-8')*(1+abs(att)) and er<mp.mpf('2e-8'),(k,'multiplier',ea,er)
  if not int(r['trace_present']) and ld>mp.log(mp.mpf(float.fromhex('0x1.fffffffffffffp+1023'))):overflow+=1
 else:assert int(r['branch_present'])==0
 maxlog=max(maxlog,float(el));maxarg=max(maxarg,float(ep));maxatten=max(maxatten,float(ea));maxphase=max(maxphase,float(er))
 out.append([k,status,float(ld),float(el),float(ep),float(ea),float(er)])
with (p/'independent.csv').open('w') as ff:
 wr=csv.writer(ff);wr.writerow(['case','status','reference_logD','logD_error','argD_error','atten_error','phase_error']);wr.writerows(out)
print(len(rows),'cases',dict(counts),'status counts',overflow,'finite multiplier despite unrepresentable trace',maxlog,'max logD',maxarg,'argD',maxatten,'atten',maxphase,'phase errors')
