"""Independent 100-digit unscaled E/H characteristic matrix and field integral."""
import csv,sys,collections,math
from pathlib import Path
import mpmath as mp
mp.mp.dps=100
p=Path(sys.argv[1])
def f(x):return mp.mpf(float(x))
rows=list(csv.DictReader((p/'summary.csv').open()))
layers=collections.defaultdict(list)
for r in csv.DictReader((p/'layers.csv').open()):layers[int(r['case'])].append(r)
out=[];underflow=positive=zero=quadratures=subtraction_lost=0;maxlog=maxA=maxledger=0
for r in rows:
 k=int(r['case']);l=f(r['wavelength']);ni=f(r['incident']);ne=f(r['exit'])
 a=[(mp.mpc(f(q['nreal']),f(q['nimag'])),2*mp.pi/l*f(q['width']),q) for q in layers[k]]
 def back(E,H,n,u):
  c,s=mp.cos(n*u),mp.sin(n*u)
  return c*E-1j*s/n*H,-1j*n*s*E+c*H
 E,H=mp.mpc(1),mp.mpc(ne);centers={}
 for j in reversed(range(len(a))):
  n,u,_=a[j];centers[j]=back(E,H,n,u/2);E,H=back(E,H,n,u)
 den=E+H/ni;t=2/den;rr=(E-H/ni)/den;T=abs(t)**2*ne/ni;R=abs(rr)**2
 total=mp.mpf(0)
 for j,(n,u,q) in enumerate(a):
  if not u or not n.real or not n.imag:
   assert float(q['A'])==0 and float(q['logA'])==-math.inf
   zero+=1;out.append([k,j,0,-math.inf,0,0]);continue
  ec,hc=centers[j];x=n.imag*u;y=n.real*u
  # Arbitrary precision enables direct hyperbolic/trigonometric integrals.
  sh=mp.sinh(x)/x if x else 1;si=mp.sin(y)/y if y else 1
  A=n.real*n.imag*u/ni*abs(t)**2*(abs(ec)**2*(sh+si)+abs(hc/n)**2*(sh-si))
  assert A>0,(k,j,A)
  logA=mp.log(A);el=abs(logA-f(q['logA']));ea=abs(A-f(q['A']))
  assert el<mp.mpf('2e-9')*(1+abs(logA)),(k,j,'logA',el)
  assert ea<mp.mpf('1e-9'),(k,j,'A',ea)
  if k%9==0 and u<30 and j==0:
   # Independent direct quadrature of actual field (not parity integral).
   direct=2*n.real*n.imag/ni*abs(t)**2*mp.quad(lambda z:abs(ec*mp.cos(n*z)+1j*hc/n*mp.sin(n*z))**2,[-u/2,0,u/2])
   assert abs(direct-A)<mp.mpf('1e-60')*A,(k,j,'quad',direct,A)
   quadratures+=1
  total+=A;positive+=1
  if float(A)==0:
   assert float(q['A'])==0 and math.isfinite(float(q['logA']));underflow+=1
  maxlog=max(maxlog,float(el));maxA=max(maxA,float(ea))
  out.append([k,j,float(A),float(logA),float(el),float(ea)])
 # Extremely tiny absorption may be beneath even the 100-digit ledger
 # precision, but positive integral remains independently checked.
 assert abs(1-R-T-total)<mp.mpf('1e-65'),(k,'ledger',1-R-T-total)
 assert abs(total-f(r['sumA']))<mp.mpf('1e-9')
 maxledger=max(maxledger,abs(float(r['residual'])))
 if total>0 and float(r['flux_subtraction_A'])<=0 and float(total)>0:subtraction_lost+=1
with (p/'independent.csv').open('w') as ff:
 writer=csv.writer(ff);writer.writerow(['case','layer','reference_A','reference_logA','logA_error','A_error']);writer.writerows(out)
print(len(rows),'cases',len(out),'layer rows',positive,'positive',zero,'zero',underflow,'positive underflows',subtraction_lost,'losses not positive in linear flux subtraction',quadratures,'quadratures',maxlog,'max logA error',maxA,'A error',maxledger,'native ledger residual')
