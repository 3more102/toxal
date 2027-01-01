"""Exact rational references to represented binary64 CSR, no native code."""
import csv,sys,collections
from pathlib import Path
from fractions import Fraction as Q
p=Path(sys.argv[1])
def f(s):return Q.from_float(float(s))
def table(n):return list(csv.DictReader((p/n).open()))
def group(n):
 d=collections.defaultdict(list)
 for r in table(n):d[int(r['case'])].append(r)
 return d
def dot(a,b):return sum((x*y for x,y in zip(a,b)),Q(0))
def matvec(a,x):return [dot(row,x) for row in a]
def solve(a,b):
 m=[row[:]+[v] for row,v in zip(a,b)];n=len(b)
 for i in range(n):
  assert m[i][i]>0 # SPD via exact elimination
  for j in range(i+1,n):
   q=m[j][i]/m[i][i]
   if q:
    for k in range(i,n+1):m[j][k]-=q*m[i][k]
 x=[Q(0)]*n
 for i in reversed(range(n)):x[i]=(m[i][-1]-dot(m[i][i+1:n],x[i+1:]))/m[i][i]
 return x
mat=group('matrix.csv');vec=group('vectors.csv')
out=[];widths=collections.defaultdict(list)
for row in table('summary.csv'):
 k=int(row['case']);n=int(row['n']);a=[[Q(0)]*n for _ in range(n)]
 for m in mat[k]:a[int(m['i'])][int(m['j'])]=f(m['value'])
 b,c,x,z,w=[[f(r[key]) for r in vec[k]] for key in ('b','c','x','z','w')]
 exact=dot(c,solve(a,b)); rr=[v-q for v,q in zip(b,matvec(a,x))];ss=[v-q for v,q in zip(c,matvec(a,z))]
 corr=dot(c,x)+dot(z,rr)
 dd=[a[i][i]-sum(abs(a[i][j])*w[j]/w[i] for j in range(n) if j!=i) for i in range(n)]
 status=int(row['status'])
 if status==0:
  l,u=f(row['lower']),f(row['upper']);rad=f(row['radius'])
  assert l<=exact<=u
  assert f(row['center_lo'])<=corr<=f(row['center_hi'])
  assert all(d>0 for d in dd) and 0<f(row['min_diagonal'])<=min(dd)
  r2=sum(r*r/d for r,d in zip(rr,dd));s2=sum(s*s/d for s,d in zip(ss,dd))
  assert f(row['primal_norm'])**2>=r2 and f(row['dual_norm'])**2>=s2
  assert rad*rad>=r2*s2 and abs(exact-corr)<=rad
  widths[n,int(row['kind'])].append((int(row['trial']),float(u-l)))
  out.append([k,n,int(row['kind']),int(row['trial']),status,float(exact),float(corr),float(u-l),float(rad),float(abs(exact-corr))])
 else:
  assert status==1 and min(dd)<=0
  out.append([k,n,int(row['kind']),int(row['trial']),status,float(exact),float(corr),0,0,float(abs(exact-corr))])
for key,ww in widths.items():
 d=dict(ww)
 assert d[3]<=d[2] and d[2]<=d[1]
with (p/'independent.csv').open('w') as ff:
 wr=csv.writer(ff);wr.writerow(['case','n','kind','trial','status','exact_goal','corrected_goal','width','radius','correction_error']);wr.writerows(out)
print(len(out),'exact rational solves,',sum(r[4]==0 for r in out),'certified;',sum(r[4]!=0 for r in out),'explicit abstentions')
print('max certified radius',max(r[8] for r in out),'all center, weighted norms, radius and final goal enclosures valid')
