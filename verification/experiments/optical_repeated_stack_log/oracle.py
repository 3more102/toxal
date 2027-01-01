"""Independent 100-digit unscaled characteristic matrix powers."""
import csv,sys,collections,math
from pathlib import Path
import mpmath as mp
mp.mp.dps=100
p=Path(sys.argv[1])
def f(x):return mp.mpf(float(x))
rows=list(csv.DictReader((p/'summary.csv').open()))
layers=collections.defaultdict(list)
for r in csv.DictReader((p/'layers.csv').open()):layers[int(r['case'])].append(r)
def matrix(a,wl):
 M=mp.eye(2)
 for l in a:
  n=mp.mpc(f(l['nreal']),f(l['nimag']));delta=2*mp.pi/wl*n*f(l['width'])
  c,s=mp.cos(delta),mp.sin(delta);M=M*mp.matrix([[c,-1j*s/n],[-1j*n*s,c]])
 return M
def response(M,ni):
 E=M[0,0]+M[0,1]*ni;H=M[1,0]+M[1,1]*ni
 den=E+H/ni
 return (E-H/ni)/den,2/den
counts=collections.Counter();maxlog=maxphase=maxr=maxexpanded=0;under=expanded=0;out=[];maxcost=0
for r in rows:
 k=int(r['case']);n=int(r['repeats']);wl=f(r['wavelength']);ni=f(r['index']);a=layers[k]
 rl,t=response(matrix(a,wl)**n,ni);rr,tr=response(matrix(a[::-1],wl)**n,ni)
 logT=2*mp.log(abs(t));phase=mp.arg(t)
 status=int(r['status']);counts[status]+=1
 cost=int(r['compositions']);assert cost<=2*n.bit_length()-2 if n>1 else cost==0
 maxcost=max(maxcost,cost)
 el=ep=er=mp.mpf(0)
 if status==0:
  assert int(r['present'])==1
  el=abs(logT-f(r['logT']));ep=abs(mp.arg(mp.exp(1j*(phase-f(r['phase'])))))
  er=max(abs(rl-mp.mpc(f(r['RLreal']),f(r['RLimag']))),abs(rr-mp.mpc(f(r['RRreal']),f(r['RRimag']))))
  # Accepted outputs compared to independent high precision, no use of
  # diagnostic as proof. Absolute tolerance for phase/reflection and
  # scaled tolerance for huge attenuation.
  assert el<mp.mpf('2e-8')*(1+abs(logT)),(k,'logT',el,logT)
  assert ep<mp.mpf('2e-6'),(k,'phase',ep)
  assert er<mp.mpf('2e-8'),(k,'r',er)
  if float(mp.exp(logT))==0:assert float(r['T'])==0;under+=1
  if int(r['expanded_valid']):
   e=max(abs(f(r['expanded_logT'])-f(r['logT'])),abs(mp.mpc(f(r['expanded_Rreal']),f(r['expanded_Rimag']))-mp.mpc(f(r['RLreal']),f(r['RLimag']))))
   maxexpanded=max(maxexpanded,float(e));expanded+=1
 else:assert int(r['present'])==0
 maxlog=max(maxlog,float(el));maxphase=max(maxphase,float(ep));maxr=max(maxr,float(er))
 out.append([k,status,n,cost,float(logT),float(el),float(ep),float(er)])
with (p/'independent.csv').open('w') as ff:
 wr=csv.writer(ff);wr.writerow(['case','status','repeats','compositions','reference_logT','logT_error','phase_error','reflection_error']);wr.writerows(out)
print(len(rows),'cases',dict(counts),'status counts',under,'underflows',expanded,'expanded native controls',maxcost,'max compositions',maxlog,'max logT error',maxphase,'phase',maxr,'reflection',maxexpanded,'expanded discrepancy')
