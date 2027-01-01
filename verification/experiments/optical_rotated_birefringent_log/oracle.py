"""Independent 120-digit unscaled coupled 4x4 transfer and Jones reference."""
import csv,sys,collections,math
from pathlib import Path
import mpmath as mp
mp.mp.dps=120
p=Path(sys.argv[1])
def f(x):return mp.mpf(float(x))
rows=list(csv.DictReader((p/'summary.csv').open()))
layers=collections.defaultdict(list)
for r in csv.DictReader((p/'layers.csv').open()):layers[int(r['case'])].append(r)
def stokes(v):
 x,y=v;I=abs(x)**2+abs(y)**2
 return (I,(abs(x)**2-abs(y)**2)/I,2*mp.re(x*mp.conj(y))/I,-2*mp.im(x*mp.conj(y))/I) if I else (I,0,0,0)
out=[];counts=collections.Counter();maxlog=maxs=maxled=0;under=undefined=ref_singular=0;maxcond=0
for r in rows:
 k=int(r['case']);wl=f(r['wavelength']);ni=f(r['incident']);ne=f(r['exit'])
 x=mp.mpc(f(r['Exr']),f(r['Exi']));y=mp.mpc(f(r['Eyr']),f(r['Eyi']));a=mp.matrix([x,y])/mp.sqrt(abs(x)**2+abs(y)**2)
 M=mp.eye(4)
 for q in layers[k]:
  n=[mp.sqrt(mp.mpc(f(q['e1r']),f(q['e1i']))),mp.sqrt(mp.mpc(f(q['e2r']),f(q['e2i'])))]
  u=2*mp.pi/wl*f(q['width']);angle=f(q['angle']);c,s=mp.cos(angle),mp.sin(angle)
  Q=mp.matrix([[c,-s],[s,c]]);co=[];B=[];D=[]
  for v in n:
   co.append(mp.cos(v*u));si=mp.sin(v*u);B.append(-1j*si/v);D.append(-1j*v*si)
  def block(v):return Q*mp.diag(v)*Q.T
  bc,bb,bd=block(co),block(B),block(D)
  P=mp.matrix(4)
  for i in range(2):
   for j in range(2):
    P[i,j]=P[i+2,j+2]=bc[i,j];P[i,j+2]=bb[i,j];P[i+2,j]=bd[i,j]
  M=M*P
 F=M*mp.matrix([[1,0],[0,1],[ne,0],[0,ne]])
 # Reference column normalization only for checking entrance condition
 # and stable high-precision inversion; no native layerwise scaling.
 scales=[max(abs(F[i,j]) for i in range(4)) for j in range(2)]
 E=mp.matrix([[F[i,j]/scales[j] for j in range(2)] for i in range(2)])
 H=mp.matrix([[F[i+2,j]/scales[j] for j in range(2)] for i in range(2)])
 D=E+H/ni;det=mp.det(D)
 status=int(r['status']);counts[status]+=1
 if not det:
  assert status!=0,(k,'native resolved rank lost in 120 digits');ref_singular+=1
  out.append([k,status,math.inf,0,0,0,0]);continue
 cond=max(sum(abs(D[i,j]) for j in range(2)) for i in range(2))*max(sum(abs(v) for v in row) for row in [[D[1,1],-D[0,1]],[-D[1,0],D[0,0]]])/abs(det)
 if status!=0:out.append([k,status,float(cond),0,0,0,0]);continue
 assert cond<mp.mpf('1e8')*(1+mp.mpf('1e-5')),(k,cond)
 z=mp.lu_solve(D,2*a);rr=(E-H/ni)*z/2;tt=mp.matrix([z[j]/scales[j]*mp.sqrt(ne/ni) for j in range(2)])
 R,T=stokes(rr),stokes(tt)
 errs=[];ses=[]
 for name,q in [('R',R),('T',T)]:
  P=q[0]
  # Exact-zero reflection reference can retain sub-precision noise from
  # arithmetic, so only matched empty model is exact structural control.
  if not layers[k] and ni==ne and name=='R':
   assert not int(r[name+'defined']);undefined+=1;errs.append(0.);ses.append(0.);continue
  assert bool(int(r[name+'defined']))==bool(P),(k,name,P)
  le=abs(mp.log(P)-f(r['log'+name]));se=max(abs(q[j]-f(r[name+'s'+str(j)])) for j in range(1,4))
  assert le<mp.mpf('2e-7')*(1+abs(mp.log(P))) and se<mp.mpf('2e-7'),(k,name,le,se)
  if float(P)==0:assert float(r[name])==0;under+=1
  errs.append(float(le));ses.append(float(se))
 residual=1-R[0]-T[0]
 assert abs(residual-f(r['unaccounted']))<mp.mpf('2e-7')
 maxlog=max(maxlog,*errs);maxs=max(maxs,*ses);maxled=max(maxled,float(abs(residual-f(r['unaccounted']))));maxcond=max(maxcond,float(cond))
 out.append([k,status,float(cond),*errs,*ses])
with (p/'independent.csv').open('w') as ff:
 wr=csv.writer(ff);wr.writerow(['case','status','reference_condition','logR_error','logT_error','R_stokes_error','T_stokes_error']);wr.writerows(out)
print(len(rows),'cases',dict(counts),'status counts',under,'underflows retain Stokes',undefined,'zero fields',ref_singular,'independent rank lost at 120 digits',maxlog,'max log power error',maxs,'Stokes error',maxled,'unaccounted error',maxcond,'max resolved reference condition')
