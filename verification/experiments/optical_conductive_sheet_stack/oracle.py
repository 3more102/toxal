"""Independent 100-digit unscaled E/H transfer, sheet and bulk field integrals."""
import csv,sys,collections,math
from pathlib import Path
import mpmath as mp
mp.mp.dps=100
p=Path(sys.argv[1])
def f(x):return mp.mpf(float(x))
rows=list(csv.DictReader((p/'summary.csv').open()))
elements=collections.defaultdict(list)
for r in csv.DictReader((p/'elements.csv').open()):elements[int(r['case'])].append(r)
out=[];maxlog=maxA=maxR=maxT=maxphase=maxledger=0;under=positive=zero=0
for r in rows:
 k=int(r['case']);l=f(r['wavelength']);ni=f(r['incident']);ne=f(r['exit'])
 data=[(int(q['kind']),mp.mpc(f(q['real']),f(q['imag'])),2*mp.pi/l*f(q['width']),q) for q in elements[k]]
 def back(E,H,n,u):
  c,s=mp.cos(n*u),mp.sin(n*u);return c*E-1j*s/n*H,-1j*n*s*E+c*H
 E,H=mp.mpc(1),mp.mpc(ne);saved={}
 for j in reversed(range(len(data))):
  kind,v,u,q=data[j]
  if kind:
   saved[j]=(E,H);H+=v*E
  else:
   saved[j]=back(E,H,v,u/2);E,H=back(E,H,v,u)
 den=E+H/ni;t=2/den;rr=(E-H/ni)/den
 logT=2*mp.log(abs(t))+mp.log(ne/ni);phase=mp.arg(t)
 eT=abs(logT-f(r['logT']));ep=abs(mp.arg(mp.exp(1j*(phase-f(r['phase'])))));eR=abs(rr-mp.mpc(f(r['rreal']),f(r['rimag'])))
 assert eT<mp.mpf('2e-9')*(1+abs(logT)) and ep<mp.mpf('2e-9') and eR<mp.mpf('2e-9'),(k,eT,ep,eR)
 total=mp.mpf(0)
 for j,(kind,v,u,q) in enumerate(data):
  ec,hc=saved[j]
  if kind:A=v.real/ni*abs(t*ec)**2
  elif not u or not v.real or not v.imag:A=mp.mpf(0)
  else:
   x=v.imag*u;y=v.real*u;sh=mp.sinh(x)/x if x else 1;si=mp.sin(y)/y if y else 1
   A=v.real*v.imag*u/ni*abs(t)**2*(abs(ec)**2*(sh+si)+abs(hc/v)**2*(sh-si))
  total+=A
  if not A:
   assert float(q['A'])==0 and float(q['logA'])==-math.inf;zero+=1;out.append([k,j,kind,0,-math.inf,0]);continue
  assert A>0
  logA=mp.log(A);el=abs(logA-f(q['logA']));ea=abs(A-f(q['A']))
  assert el<mp.mpf('2e-9')*(1+abs(logA)) and ea<mp.mpf('1e-9'),(k,j,el,ea)
  if float(A)==0:
   assert float(q['A'])==0 and math.isfinite(float(q['logA']));under+=1
  positive+=1;maxlog=max(maxlog,float(el));maxA=max(maxA,float(ea))
  out.append([k,j,kind,float(A),float(logA),float(el)])
 assert abs(1-abs(rr)**2-mp.exp(logT)-total)<mp.mpf('1e-60'),(k,'ledger')
 assert abs(total-f(r['sumA']))<mp.mpf('1e-9')
 maxR=max(maxR,float(eR));maxT=max(maxT,float(eT));maxphase=max(maxphase,float(ep));maxledger=max(maxledger,abs(float(r['residual'])))
with (p/'independent.csv').open('w') as ff:
 wr=csv.writer(ff);wr.writerow(['case','element','kind','reference_A','reference_logA','logA_error']);wr.writerows(out)
print(len(rows),'cases',len(out),'element rows',positive,'positive',zero,'zero',under,'absorption underflows',maxlog,'max logA error',maxA,'A error',maxR,'reflection',maxT,'logT',maxphase,'phase',maxledger,'ledger')
