"""Independent 100-digit scalar channel matrices and full complex Jones/Stokes."""
import csv,sys,collections,math
from pathlib import Path
import mpmath as mp
mp.mp.dps=100
p=Path(sys.argv[1])
def f(x):return mp.mpf(float(x))
rows=list(csv.DictReader((p/'summary.csv').open()))
layers=collections.defaultdict(list)
for r in csv.DictReader((p/'layers.csv').open()):layers[int(r['case'])].append(r)
def direct(a,ni,ne):
 def back(E,H,n,u):
  c,s=mp.cos(n*u),mp.sin(n*u)
  return c*E-1j*s/n*H,-1j*n*s*E+c*H
 E,H=mp.mpc(1),mp.mpc(ne);mid=[]
 for n,u in reversed(a):
  mid.append(back(E,H,n,u/2));E,H=back(E,H,n,u)
 den=E+H/ni;t=2/den;r=(E-H/ni)/den;A=mp.mpf(0)
 for (n,u),(ec,hc) in zip(a,reversed(mid)):
  if not u or not n.real or not n.imag:continue
  x=n.imag*u;y=n.real*u;sh=mp.sinh(x)/x if x else 1;si=mp.sin(y)/y if y else 1
  A+=n.real*n.imag*u/ni*abs(t)**2*(abs(ec)**2*(sh+si)+abs(hc/n)**2*(sh-si))
 return r,t*mp.sqrt(ne/ni),A
def stokes(bp,bm):
 # Full Jones state reconstructed in laboratory x,y basis, not native
 # circular cross-term formula. Then normalize by exact incident power.
 x=(bp+bm)/mp.sqrt(2);y=1j*(bp-bm)/mp.sqrt(2)
 I=abs(x)**2+abs(y)**2
 return (I,(abs(x)**2-abs(y)**2)/I,2*mp.re(x*mp.conj(y))/I,-2*mp.im(x*mp.conj(y))/I) if I else (I,0,0,0)
out=[];maxlog=maxs=maxled=0;under=undefined=0
for r in rows:
 k=int(r['case']);wl=f(r['wavelength']);ni=f(r['incident']);ne=f(r['exit'])
 x=mp.mpc(f(r['Exr']),f(r['Exi']));y=mp.mpc(f(r['Eyr']),f(r['Eyi']))
 norm=mp.sqrt(abs(x)**2+abs(y)**2);ap=(x-1j*y)/(mp.sqrt(2)*norm);am=(x+1j*y)/(mp.sqrt(2)*norm)
 a=[(mp.sqrt(mp.mpc(f(q['epr']),f(q['epi']))),2*mp.pi/wl*f(q['width'])) for q in layers[k]]
 b=[(mp.sqrt(mp.mpc(f(q['emr']),f(q['emi']))),2*mp.pi/wl*f(q['width'])) for q in layers[k]]
 rp,tp,Ap=direct(a,ni,ne);rm,tm,Am=direct(b,ni,ne)
 R=stokes(ap*rp,am*rm);T=stokes(ap*tp,am*tm);A=abs(ap)**2*Ap+abs(am)**2*Am
 assert abs(R[0]+T[0]+A-1)<mp.mpf('1e-65')
 errlog=[];errs=[]
 for name,q in [('R',R),('T',T)]:
  P=q[0];defined=P!=0
  assert bool(int(r[name+'defined']))==defined,(k,name,defined)
  if not defined:
   assert float(r['log'+name])==-math.inf;undefined+=1;errlog.append(0.);errs.append(0.);continue
  le=abs(mp.log(P)-f(r['log'+name]));se=max(abs(q[j]-f(r[name+'s'+str(j)])) for j in range(1,4))
  assert le<mp.mpf('2e-8')*(1+abs(mp.log(P))) and se<mp.mpf('2e-8'),(k,name,le,se)
  if float(P)==0:assert float(r[name])==0;under+=1
  errlog.append(float(le));errs.append(float(se))
 if A:
  ae=abs(mp.log(A)-f(r['logA']));assert ae<mp.mpf('2e-8')*(1+abs(mp.log(A))),(k,'logA',ae)
 else:assert float(r['logA'])==-math.inf;ae=0.
 maxlog=max(maxlog,*errlog,float(ae));maxs=max(maxs,*errs);maxled=max(maxled,abs(float(r['residual'])))
 out.append([k,float(mp.log(R[0])) if R[0] else -math.inf,float(mp.log(T[0])) if T[0] else -math.inf,float(mp.log(A)) if A else -math.inf,*errlog,*errs,float(ae)])
with (p/'independent.csv').open('w') as ff:
 wr=csv.writer(ff);wr.writerow(['case','ref_logR','ref_logT','ref_logA','logR_error','logT_error','R_stokes_error','T_stokes_error','logA_error']);wr.writerows(out)
print(len(rows),'cases',under,'polarized power underflows retaining Stokes',undefined,'undefined zero fields',maxlog,'max log power error',maxs,'max normalized Stokes error',maxled,'native ledger')
