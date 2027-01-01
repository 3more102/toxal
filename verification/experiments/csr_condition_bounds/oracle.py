import csv,sys,math
from pathlib import Path
from collections import defaultdict
from fractions import Fraction
import mpmath as mp
import numpy as np
mp.mp.dps=100
p=Path(sys.argv[1])
def table(name):
 return [{k:float(v) for k,v in r.items()} for r in csv.DictReader((p/(name+'.csv')).open())]
M=defaultdict(list);W=defaultdict(list)
for r in table('matrix'):M[int(r['id'])].append((int(r['i']),int(r['j']),Fraction(r['a'])))
for r in table('witness'):W[int(r['id']),int(r['estimate_mode']),int(r['kind'])].append(Fraction(r['w']))
meta={int(r['id']):r for r in table('summary')}
def mm(f):return mp.mpf(f.numerator)/f.denominator
refs={}
for id,A in M.items():
 n=int(meta[id]['n']);kind=int(meta[id]['kind'])
 norms=[Fraction(0)]*n
 for i,j,a in A:norms[i]+=abs(a)
 An=max(norms)
 if kind==6:cond=mp.inf
 elif kind in (0,8):
  d=[a for i,j,a in A if i==j];cond=mm(max(d)/min(d))
 elif kind in (1,2):
  # SPD tridiagonal M-matrix: positive pivots and inverse entrywise nonnegative,
  # so the maximum row sum of inverse is obtained by independent A^-1*1.
  diag=[mp.mpf(0)]*n;off=[mp.mpf(0)]*(n-1);b=[mp.mpf(1)]*n
  for i,j,a in A:
   if i==j:diag[i]=mm(a)
   elif i==j+1:off[j]=mm(a)
  scale=max(diag);diag=[a/scale for a in diag];off=[a/scale for a in off]
  for i in range(1,n):
   assert diag[i-1]>0;l=off[i-1]/diag[i-1];diag[i]-=l*off[i-1];b[i]-=l*b[i-1]
  assert diag[-1]>0;b[-1]/=diag[-1]
  for i in range(n-2,-1,-1):b[i]=(b[i]-off[i]*b[i+1])/diag[i]
  assert min(b)>0;cond=mm(An)*max(b)/scale
 else:
  a=mp.matrix(n,n)
  for i,j,v in A:a[i,j]=mm(v)
  scale=max(abs(v) for v in a);a=a/scale;mp.cholesky(a)
  inv=a**-1;cond=mm(An)/scale*max(sum(abs(inv[i,j]) for j in range(n)) for i in range(n))
 refs[id]=(n,A,An,cond)
rows=[];lowchecks=0;upchecks=0;nulls=0;upper_none=0;ratios=[]
for r in table('summary'):
 id,mode=int(r['id']),int(r['estimate_mode']);n,A,An,cond=refs[id]
 assert Fraction(r['norm_lo'])<=An
 if math.isfinite(r['norm_hi']):assert Fraction(r['norm_hi'])>=An
 x=W[id,mode,0]
 if x:
  assert len(x)==n and max(abs(v) for v in x)>0
  ax=[Fraction(0)]*n
  for i,j,a in A:ax[i]+=a*x[j]
  if r['null_witness']:
   assert all(v==0 for v in ax);assert math.isinf(cond);nulls+=1
  else:
   lower=An*sum(map(abs,x))/sum(map(abs,ax))
   assert Fraction(r['lower'])<=lower,(id,mode,r['lower'],float(lower));lowchecks+=1
 if not r['null_witness'] and not math.isinf(cond):
  assert mp.mpf(r['lower'])<=cond*(1+mp.mpf('1e-85')),(id,mode,r['lower'],cond)
 if r['upper_available']:
  assert not math.isinf(cond);w=W[id,mode,1];assert len(w)==n and min(w)>0
  bw=[Fraction(0)]*n
  for i,j,a in A:bw[i]+=(a if i==j else -abs(a))*w[j]
  assert min(bw)>0
  up=An*max(w)/min(bw)
  assert Fraction(r['upper'])>=up and mp.mpf(r['upper'])>=cond*(1-mp.mpf('1e-85'))
  upchecks+=1;ratios.append(float(mp.mpf(r['upper'])/cond))
 else:upper_none+=1
 rows.append([id,r['kind'],n,mode,r['lower'],r['upper'] if r['upper_available'] else float('nan'),float(cond),float(mp.mpf(r['lower'])/cond) if mp.isfinite(cond) else float('nan'),float(mp.mpf(r['upper'])/cond) if r['upper_available'] else float('nan'),r['null_witness'],r['probe_solves'],r['comparison_solves']])
with (p/'independent.csv').open('w') as f:
 w=csv.writer(f);w.writerow(['id','kind','n','mode','lower','upper','high_precision_condition','lower_over_reference','upper_over_reference','exact_null_witness','probe_solves','comparison_solves']);w.writerows(rows)
print('independent high-precision conditions',len(refs),'exact lower witnesses',lowchecks,'exact upper witnesses',upchecks,'exact null witnesses',nulls,'upper abstentions',upper_none,'max qualified upper/reference',max(ratios),'all brackets contain independent condition')
