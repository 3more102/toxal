"""Independent arbitrary precision unscaled transfer matrices; fixed independent
32/48 point Gauss-Legendre and partitions based on model phase, not adaptive nodes."""
import csv,sys,math,collections
from pathlib import Path
import mpmath as mp
mp.mp.dps=65
p=Path(sys.argv[1])
def f(x): return mp.mpf(float(x))
def read(n):return list(csv.DictReader((p/n).open()))
layers=collections.defaultdict(list);knots=collections.defaultdict(list);channels=collections.defaultdict(list)
for r in read('layers.csv'):layers[int(r['case'])].append((mp.mpc(f(r['nreal']),f(r['nimag'])),f(r['width'])))
for r in read('knots.csv'):knots[int(r['case'])].append((f(r['k']),f(r['rho'])))
for r in read('channels.csv'):channels[int(r['case'])].append(r)
nodes={n:mp.gauss_quadrature(n,'legendre') for n in [24,36]}
def ref(c,ni,ne,n):
 a=layers[c];ks=knots[c];nc=len(a)+2;total=[mp.mpf(0)]*(2*nc)
 def power(k):
  E,H=mp.mpc(1),mp.mpc(ne);centers=[]
  for idx,d in reversed(a):
   u=2*mp.pi*k*d
   def back(E,H,z):return E*mp.cos(idx*z)-1j*H*mp.sin(idx*z)/idx,H*mp.cos(idx*z)-1j*idx*E*mp.sin(idx*z)
   centers.append((back(E,H,u/2),u));E,H=back(E,H,u)
  den=E+H/ni;t=2/den;r=(E-H/ni)/den
  ans=[abs(r)**2,abs(t)**2*ne/ni]
  for (idx,_),((ec,hc),u) in zip(a,reversed(centers)):
   if not idx.real or not idx.imag or not u:ans.append(mp.mpf(0));continue
   x=idx.imag*u;y=idx.real*u
   sh=mp.sinh(x)/x if x else 1;si=mp.sin(y)/y if y else 1
   ans.append(idx.real*idx.imag*u/ni*abs(t)**2*(abs(ec)**2*(sh+si)+abs(hc/idx)**2*(sh-si)))
  return ans
 mass=mp.mpf(0);xx,ww=nodes[n]
 for (ka,ra),(kb,rb) in zip(ks,ks[1:]):
  if not (ra or rb):continue
  mass+=(kb-ka)*(ra+rb)/2
  # Independent fixed partition and higher polynomial quadrature.
  count=max(1,int(mp.ceil(2*mp.pi*(kb-ka)*sum(abs(idx)*d for idx,d in a)/2)))
  for j in range(count):
   for x,w in zip(xx,ww):
    z=(j+(x+1)/2)/count;k=ka+(kb-ka)*z;rho=ra*(1-z)+rb*z
    v=power(k);weight=(kb-ka)*rho*w/(2*count)
    for i,g in enumerate(v): total[i]+=weight*g;total[nc+i]+=weight*g*k
 return mass,total
cache={};out=[];maxlog=maxmean=maxfrac=maxref=0;resolved=budget=under=0;bw=0
for r in read('summary.csv'):
 c=int(r['case']);base=c-c%3;ni=f(r['incident']);ne=f(r['exit']);ok=int(r['status'])==0
 if base not in cache:
  m,a=ref(base,ni,ne,24);m,b=ref(base,ni,ne,36)
  for x,y in zip(a,b):
   if y: maxref=max(maxref,float(abs(x/y-1)));assert abs(x/y-1)<mp.mpf('1e-12'),(c,'reference convergence',x/y-1)
  cache[base]=m,b
 m,b=cache[base];nc=len(b)//2;assert abs(mp.log(m)-f(r['logmass']))<mp.mpf('1e-12')
 assert int(r['evals'])<=int(r['budget']);assert abs(float(r['ledger']))<1e-10
 resolved+=ok;budget+=not ok
 for j,q in enumerate(channels[c]):
  v=b[j]/m
  if not v:
   assert float(q['fraction'])==0 and float(q['log_fraction'])==-math.inf and math.isnan(float(q['mean_k']));continue
  l=mp.log(v);mean=b[nc+j]/b[j];el=float(abs(l-f(q['log_fraction'])));ef=float(abs(v-f(q['fraction'])));em=float(abs(1-f(q['mean_k'])/mean))
  if ok:
   assert el<2e-6 and em<2e-6 and ef<2e-6,(c,j,el,em,ef)
   maxlog=max(maxlog,el);maxmean=max(maxmean,em);maxfrac=max(maxfrac,ef)
  else:bw=max(bw,el)
  if float(v)==0:assert float(q['fraction'])==0 and math.isfinite(float(q['log_fraction']));under+=1
  out.append([c,j,float(v),float(l),float(mean),el,ef,em])
with (p/'independent.csv').open('w')as h:
 w=csv.writer(h);w.writerow('case channel ref_fraction ref_log_fraction ref_mean_k log_error fraction_error mean_relative_error'.split());w.writerows(out)
print('cases',resolved+budget,'converged',resolved,'budget',budget,'positive channels',len(out),'underflows',under,'max log',maxlog,'max fraction',maxfrac,'max mean rel',maxmean,'reference rel',maxref,'budget max log',bw)
