"""Independent continuous linear-permittivity Airy analytic transfer."""
import csv,sys,collections,math
from pathlib import Path
import mpmath as mp
mp.mp.dps=120
p=Path(sys.argv[1])
def f(x):return mp.mpf(float(x))
rows=list(csv.DictReader((p/'summary.csv').open()))
profiles=collections.defaultdict(list)
for r in csv.DictReader((p/'profiles.csv').open()):profiles[int(r['family'])].append(r)
refs={};errors={};out=[];converged=budget=0;max_refined=0
def ref(family,wl,ni,ne):
 M=mp.eye(2)
 for p in profiles[family]:
  a=mp.mpc(f(p['ereal_left']),f(p['eimag_left']));b=mp.mpc(f(p['ereal_right']),f(p['eimag_right']));u=2*mp.pi/wl*f(p['width'])
  if not u:continue
  if a==b:
   n=mp.sqrt(a);c,s=mp.cos(n*u),mp.sin(n*u);P=mp.matrix([[c,-s/n],[n*s,c]])
  else:
   beta=(b-a)/u;gamma=mp.root(-beta,3)
   def basis(x):
    z=gamma*(x+a/beta)
    return mp.matrix([[mp.airyai(z),mp.airybi(z)],[gamma*mp.airyai(z,1),gamma*mp.airybi(z,1)]])
   P=basis(0)*basis(u)**-1
  M=M*P
 E=M[0,0]+M[0,1]*(1j*ne);D=M[1,0]+M[1,1]*(1j*ne);den=E+D/(1j*ni)
 rr=(E-D/(1j*ni))/den;t=2/den;logT=2*mp.log(abs(t))+mp.log(ne/ni)
 return rr,logT,mp.arg(t)
for r in rows:
 k=int(r['case']);fam=int(r['family']);m=int(r['method']);n=int(r['subdivisions']);ad=int(r['adaptive'])
 if fam not in refs:refs[fam]=ref(fam,f(r['wavelength']),f(r['incident']),f(r['exit']))
 rr,logT,phase=refs[fam]
 er=abs(rr-mp.mpc(f(r['rreal']),f(r['rimag'])));el=abs(logT-f(r['logT']));ep=abs(mp.arg(mp.exp(1j*(phase-f(r['phase'])))))
 err=max(er,el,ep)
 if not ad:errors[fam,m,n]=float(err)
 else:
  if int(r['status'])==0:
   converged+=1
   assert all(float(r[x])<=1e-7 for x in ('dR','dlogT','dphase'))
   assert err<mp.mpf('1e-7'),(k,'convergence estimate',err)
  else:budget+=1
  max_refined=max(max_refined,float(err))
 if n==256 and fam in [1,2,3,4,7] and m==1:assert err<mp.mpf('1e-7'),(k,'fine fourth order',err)
 if fam in (0,6):assert err<mp.mpf('1e-7'),(k,'constant exact',err)
 out.append([k,fam,m,n,ad,float(er),float(el),float(ep),float(err)])
orders=[]
for fam in (1,2,3,4,5,7):
 for m in (0,1):
  # Asymptotic comparison between 32 and64 cells, no floor dominated.
  a,b=errors[fam,m,32],errors[fam,m,64];order=math.log2(a/b)
  orders.append((fam,m,order))
  if fam in (1,2,3,4,7):assert order>(1.8 if m==0 else 3.6),(fam,m,order)
with (p/'independent.csv').open('w') as ff:
 wr=csv.writer(ff);wr.writerow(['case','family','method','subdivisions','adaptive','reflection_error','logT_error','phase_error','max_error']);wr.writerows(out)
print(len(rows),'cases',len(refs),'Airy/constant continuous references',converged,'convergence estimates',budget,'budget limits',max_refined,'max refined error',orders,'observed convergence orders')
