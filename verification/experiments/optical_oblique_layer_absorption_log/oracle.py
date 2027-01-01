"""Independent 100-digit unscaled E/H transfer and complete TE/TM field integral."""
import csv,sys,collections,math
from pathlib import Path
import mpmath as mp
mp.mp.dps=100
p=Path(sys.argv[1])
def f(x):return mp.mpf(float(x))
rows=list(csv.DictReader((p/'summary.csv').open()))
layers=collections.defaultdict(list)
for r in csv.DictReader((p/'layers.csv').open()):layers[int(r['case'])].append(r)
out=[];underflow=positive=zero=quadratures=subtraction_lost=0;maxlog=maxA=maxledger=0;kinds=collections.Counter();longitudinal_controls=[]
for r in rows:
 k=int(r['case']);l=f(r['wavelength']);ni=f(r['incident']);ne=f(r['exit']);s=f(r['s']);te=int(r['pol'])==0
 qi=mp.sqrt(ni**2-s**2);qe=mp.sqrt(ne**2-s**2);yi=qi if te else ni**2/qi
 kind=0 if ne>s else 1 if ne==s else 2;kinds[kind]+=1;assert int(r['exit_kind'])==kind
 e0,h0=(mp.mpc(1),qe) if te else (qe,mp.mpc(ne**2))
 a=[(mp.mpc(f(q['nreal']),f(q['nimag'])),2*mp.pi/l*f(q['width']),q) for q in layers[k]]
 def back(E,H,n,u):
  q=mp.sqrt(n*n-s*s);c,si=mp.cos(q*u),mp.sin(q*u)
  if q:
   Y=q if te else n*n/q;B,D=-1j*si/Y,-1j*si*Y
  else:B,D=(-1j*u,0) if te else (0,-1j*u*n*n)
  return c*E+B*H,D*E+c*H
 E,H=e0,h0;centers={}
 for j in reversed(range(len(a))):
  n,u,_=a[j];centers[j]=back(E,H,n,u/2);E,H=back(E,H,n,u)
 den=E+H/yi;t=2/den;rr=(E-H/yi)/den
 T=abs(t)**2*mp.re(e0*mp.conj(h0))/yi;R=abs(rr)**2
 total=mp.mpf(0);longitudinal_total=mp.mpf(0)
 for j,(n,u,rj) in enumerate(a):
  if not u or not n.real or not n.imag:
   assert float(rj['A'])==0 and float(rj['logA'])==-math.inf
   zero+=1;out.append([k,j,0,-math.inf,0,0,0]);continue
  q=mp.sqrt(n*n-s*s);Y=q if te else n*n/q
  ec,hc=centers[j];x=q.imag*u;y=q.real*u
  sh=mp.sinh(x)/x if x else 1;si=mp.sin(y)/y if y else 1
  Jc=u/2*(sh+si);Js=u/2*(sh-si)
  Et=abs(ec)**2*Jc+abs(hc/Y)**2*Js
  Ht=abs(hc)**2*Jc+abs(Y*ec)**2*Js
  Ez=0 if te else abs(s/(n*n))**2*Ht
  pref=2*n.real*n.imag/yi*abs(t)**2;A=pref*(Et+Ez);longitudinal_total+=pref*Ez
  assert A>0,(k,j,A)
  logA=mp.log(A);el=abs(logA-f(rj['logA']));ea=abs(A-f(rj['A']))
  assert el<mp.mpf('2e-8')*(1+abs(logA)),(k,j,'logA',el)
  assert ea<mp.mpf('1e-8'),(k,j,'A',ea)
  if k%11==0 and u<30 and j==0:
   def density(z):
    c,si=mp.cos(q*z),mp.sin(q*z)
    ee=ec*c+1j*hc/Y*si;hh=hc*c+1j*Y*ec*si
    return abs(ee)**2+(0 if te else abs(s*hh/(n*n))**2)
   direct=pref*mp.quad(density,[-u/2,0,u/2])
   assert abs(direct-A)<mp.mpf('1e-50')*A,(k,j,'quad',direct,A)
   quadratures+=1
  total+=A;positive+=1
  if float(A)==0:
   assert float(rj['A'])==0 and math.isfinite(float(rj['logA']));underflow+=1
  maxlog=max(maxlog,float(el));maxA=max(maxA,float(ea))
  out.append([k,j,float(A),float(logA),float(el),float(ea),float(pref*Ez/A)])
 assert abs(1-R-T-total)<mp.mpf('1e-40'),(k,'ledger',1-R-T-total)
 assert abs(total-f(r['sumA']))<mp.mpf('1e-8')
 maxledger=max(maxledger,abs(float(r['residual'])))
 if total>0 and float(r['flux_subtraction_A'])<=0 and float(total)>0:subtraction_lost+=1
 if not te and total>0:longitudinal_controls.append(float(longitudinal_total/total))
with (p/'independent.csv').open('w') as ff:
 writer=csv.writer(ff);writer.writerow(['case','layer','reference_A','reference_logA','logA_error','A_error','longitudinal_fraction']);writer.writerows(out)
print(len(rows),'cases',len(out),'layer rows',positive,'positive',zero,'zero',underflow,'underflows',subtraction_lost,'losses missing in subtraction',quadratures,'quadratures',dict(kinds),'exit kinds',maxlog,'max logA error',maxA,'A error',maxledger,'ledger residual',max(longitudinal_controls),'max TM longitudinal fraction')
