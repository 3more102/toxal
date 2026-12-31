import csv,sys,math
from pathlib import Path
from collections import defaultdict,Counter
import mpmath as mp
import numpy as np
mp.mp.dps=80
p=Path(sys.argv[1]);out=Path(sys.argv[2]);out.mkdir(exist_ok=True,parents=True)
def read(n):return list(csv.DictReader(open(p/n)))
M=mp.mpf;scale=M('0.0000006')
def power(wl,n0,ns,n,d):
 # Independent exact E/H characteristic matrix propagation; not the
 # native reflection Möbius recurrence or its chain derivative.
 a,b,c,e=mp.mpc(1),mp.mpc(0),mp.mpc(0),mp.mpc(1)
 for ni,di in zip(n,d):
  q=2*mp.pi*ni*di/wl;co=mp.cos(q);si=1j*mp.sin(q)
  a,b,c,e=co*a+si/ni*c,co*b+si/ni*e,si*ni*a+co*c,si*ni*b+co*e
 u0=a+b*n0;u1=c+e*n0;v0=a-b*n0;v1=c-e*n0
 rr=(ns*u0-u1)/(v1-ns*v0);tt=u0+rr*v0
 return abs(rr)**2,ns/n0*abs(tt)**2
summ=read('summary.csv');design=defaultdict(list);spect=defaultdict(list);hist=defaultdict(list)
for name,d in [('design.csv',design),('spectrum.csv',spect),('history.csv',hist)]:
 for r in read(name):d[int(r['case'])].append(r)
maxR=maxT=max_cons=max_objective=max_grad=max_pg=0;records=[];rows=0;grads=0
for r in summ:
 i=int(r['case']);z=design[i];ns=M(r['substrate']);n=[M(t['index']) for t in z]
 d0=[M(t['initial_m']) for t in z];d1=[M(t['final_m']) for t in z];lo=[M(t['lo_m']) for t in z];hi=[M(t['hi_m']) for t in z]
 for x,a,b in zip(d1,lo,hi):assert a<=x<=b
 train=[q for q in spect[i] if q['kind']=='train'];weight=[M(t['weight']) for t in train];wls=[M(t['wavelength_m']) for t in train];den=sum(weight)
 def objective(d):return sum(w*power(wl,M(1),ns,n,d)[0] for wl,w in zip(wls,weight))/den
 for tag,d in [('initial',d0),('final',d1)]:
  obj=objective(d);err=abs(float(obj)-float(r[tag+'_train']));max_objective=max(max_objective,err)
  assert err<1e-13
  grad=[]
  for j in range(len(n)):
   h=M('1e-20')*scale;a=d.copy();b=d.copy();a[j]+=h;b[j]-=h
   v=(objective(a)-objective(b))/(2*M('1e-20'))
   diff=abs(float(v)-float(z[j][tag+'_gradient']))
   assert diff<1e-10
   max_grad=max(max_grad,diff);grad.append(float(v));grads+=1
  if tag=='final':
   x=np.array([float(v/scale) for v in d]);l=np.array([float(v/scale) for v in lo]);h=np.array([float(v/scale) for v in hi])
   pg=np.max(abs(np.clip(x-np.array(grad),l,h)-x))
   max_pg=max(max_pg,abs(pg-float(r['projected_inf'])))
   assert abs(pg-float(r['projected_inf']))<1e-10
   if r['status']=='stationary':assert pg<=1.01e-8
 for q in spect[i]:
  wl=M(q['wavelength_m'])
  for tag,d in [('initial',d0),('final',d1)]:
   R,T=power(wl,M(1),ns,n,d);rn=float(q[tag+'_R']);tn=float(q[tag+'_T'])
   maxR=max(maxR,abs(float(R)-rn));maxT=max(maxT,abs(float(T)-tn));max_cons=max(max_cons,abs(rn+tn-1))
   assert abs(float(R)-rn)<1e-12 and abs(float(T)-tn)<1e-12 and abs(rn+tn-1)<1e-11
   rows+=1
 for kind in ('heldout','dense'):
  a=[q for q in spect[i] if q['kind']==kind]
  for tag in ('initial','final'):
   v=np.mean([float(q[tag+'_R']) for q in a]);assert abs(v-float(r[tag+'_'+('holdout' if kind=='heldout' else kind)]))<1e-13
 for a,b in zip(hist[i],hist[i][1:]):
  assert float(b['objective'])<float(a['objective'])
  assert float(b['slope'])<0 and float(b['objective'])<=float(a['objective'])+1e-4*float(b['slope'])+1e-16
  assert int(b['evaluations'])>int(a['evaluations'])
 assert int(r['evaluations'])>=int(hist[i][-1]['evaluations'])
 assert float(r['final_train'])<float(r['initial_train'])
 records.append(dict(case=i,family=r['family'],band=r['band'],seed=r['seed'],status=r['status'],initial_train=r['initial_train'],final_train=r['final_train'],initial_heldout=r['initial_holdout'],final_heldout=r['final_holdout'],initial_dense=r['initial_dense'],final_dense=r['final_dense'],training_relative_reduction=1-float(r['final_train'])/float(r['initial_train']),heldout_relative_reduction=1-float(r['final_holdout'])/float(r['initial_holdout'])))
with open(out/'verified.csv','w') as f:
 w=csv.DictWriter(f,fieldnames=list(records[0]));w.writeheader();w.writerows(records)
print('native configurations',len(summ),'status counts',Counter(r['status'] for r in summ),'high precision spectrum observations',rows,'weighted gradient observations',grads)
print('max native independent R,T,conservation',maxR,maxT,max_cons)
print('max objective, gradient, independently projected norm disagreement',max_objective,max_grad,max_pg)
print('all accepted line search steps',sum(len(x)-1 for x in hist.values()))
print('heldout improvements',sum(float(r['final_heldout'])<float(r['initial_heldout']) for r in records),'dense improvements',sum(float(r['final_dense'])<float(r['initial_dense']) for r in records))
print('min/max train relative reduction',min(r['training_relative_reduction'] for r in records),max(r['training_relative_reduction'] for r in records))
for fam in ('0','1','2'):
 for band in ('0','1'):
  rr=[r for r in records if r['family']==fam and r['band']==band]
  best=min(rr,key=lambda r:float(r['final_train']))
  print('family band best',fam,band,best)
