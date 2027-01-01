"""Independent high-precision unscaled stack and angular numerical integral."""
import csv,sys,collections,math
from pathlib import Path
import mpmath as mp
mp.mp.dps=80
p=Path(sys.argv[1])
def f(x):return mp.mpf(float(x))
rows=list(csv.DictReader((p/'summary.csv').open()))
layers=collections.defaultdict(list)
for r in csv.DictReader((p/'layers.csv').open()):layers[int(r['family'])].append(r)
refs={};out=[];converged=budget=under=0;maxlog=maxlin=maxled=0
def calculate(fam,te,wl,ni,ne):
 a=[(mp.mpc(f(q['nreal']),f(q['nimag'])),2*mp.pi/wl*f(q['width'])) for q in layers[fam]]
 if not a and ni==ne:return [mp.mpf(0),mp.mpf(1),mp.mpf(0)]
 lossy=any(n.real*n.imag*u>0 for n,u in a)
 def response(x):
  s=ni*mp.sqrt(x);qi=mp.sqrt(ni**2-s**2);qe=mp.sqrt(ne**2-s**2);yi=qi if te else ni**2/qi
  e0,h0=(mp.mpc(1),qe) if te else (qe,mp.mpc(ne**2));E,H=e0,h0
  for n,u in reversed(a):
   q=mp.sqrt(n*n-s*s);co,si=mp.cos(q*u),mp.sin(q*u)
   if q:
    Y=q if te else n*n/q;B,D=-1j*si/Y,-1j*si*Y
   else:B,D=(-1j*u,0) if te else (0,-1j*u*n*n)
   E,H=co*E+B*H,D*E+co*H
  den=E+H/yi;R=abs((E-H/yi)/den)**2;T=abs(2/den)**2*mp.re(e0*mp.conj(h0))/yi
  return R,T,1-R-T if lossy else mp.mpf(0)
 # Scale strongly attenuated/weak components before integrating; mpmath
 # direct quadrature of unscaled matrix response, no native Gauss nodes.
 normal=response(mp.mpf(0));scale=[v if v>0 else mp.mpf(1) for v in normal]
 cut=(ne/ni)**2;intervals=[(mp.mpf(0),cut),(cut,mp.mpf(1))] if cut<1 else [(mp.mpf(0),mp.mpf(1))]
 result=[]
 for j in range(3):
  if j==2 and not lossy:result.append(mp.mpf(0));continue
  val=mp.mpf(0)
  for aa,bb in intervals:
   if j==1 and aa==cut and cut<1:continue
   def fun(t):
    if t==0 or t==1:return mp.mpf(0)
    x=aa+(bb-aa)*mp.sin(mp.pi*t/2)**2
    if x>=1:return mp.mpf(0)
    jac=(bb-aa)*mp.pi/2*mp.sin(mp.pi*t)
    return response(x)[j]/scale[j]*jac
   val+=mp.quad(fun,[0,mp.mpf('.125'),mp.mpf('.25'),mp.mpf('.5'),mp.mpf('.75'),mp.mpf('.875'),1])
  result.append(val*scale[j])
 return result
for row in rows:
 k=int(row['case']);fam=int(row['family']);pol=int(row['pol']);key=fam,pol
 if key not in refs:refs[key]=calculate(fam,pol==0,f(row['wavelength']),f(row['incident']),f(row['exit']))
 exact=refs[key];status=int(row['status']);errs=[];lin=[]
 assert int(row['evaluations'])<=int(row['budget'])
 for name,v in zip(('R','T','A'),exact):
  if v==0:assert float(row[name])==0 and float(row['log'+name])==-math.inf,(k,name,v);errs.append(0.);lin.append(0.);continue
  assert v>0
  le=abs(mp.log(v)-f(row['log'+name]));ae=abs(v-f(row[name]));errs.append(float(le));lin.append(float(ae))
  if status==0:assert le<mp.mpf('3e-6') and ae<mp.mpf('3e-7'),(k,name,le,ae)
  if name=='T' and float(v)==0:under+=1;assert math.isfinite(float(row['logT']))
 if status==0:
  converged+=1;assert float(row['indicator'])<=float(row['tolerance'])
  maxlog=max(maxlog,*errs);maxlin=max(maxlin,*lin)
 else:budget+=1
 maxled=max(maxled,float(row['ledger']))
 out.append([k,fam,pol,status,*[float(mp.log(v)) if v else -math.inf for v in exact],*errs,*lin])
with (p/'independent.csv').open('w') as ff:
 wr=csv.writer(ff);wr.writerow(['case','family','pol','status','ref_logR','ref_logT','ref_logA','logR_error','logT_error','logA_error','R_error','T_error','A_error']);wr.writerows(out)
print(len(rows),'cases',len(refs),'independent high-precision angular references',converged,'convergence estimates',budget,'budget limits',under,'underflows',maxlog,'max converged log error',maxlin,'max converged linear error',maxled,'native ledger')
