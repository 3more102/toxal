"""Exact rational independent solves and PSD verification of represented bounds."""
import csv,sys,collections,random
from fractions import Fraction as Q
from pathlib import Path
p=Path(sys.argv[1]);rng=random.Random(68101)
def f(s):return Q.from_float(float(s))
def tab(n):return list(csv.DictReader((p/n).open()))
def group(n):
 d=collections.defaultdict(list)
 for r in tab(n):d[int(r['case'])].append(r)
 return d
def dot(a,b):return sum((x*y for x,y in zip(a,b)),Q(0))
def mv(a,x):return [dot(row,x) for row in a]
def sq(a,v):return dot(v,mv(a,v))
def sub(a,b):return [[x-y for x,y in zip(u,v)] for u,v in zip(a,b)]
def add(a,b):return [[x+y for x,y in zip(u,v)] for u,v in zip(a,b)]
def solve(a,b):
 m=[row[:]+[v] for row,v in zip(a,b)];n=len(b)
 for i in range(n):
  assert m[i][i]>0
  for j in range(i+1,n):
   q=m[j][i]/m[i][i]
   if q:
    for k in range(i,n+1):m[j][k]-=q*m[i][k]
 x=[Q(0)]*n
 for i in reversed(range(n)):x[i]=(m[i][-1]-dot(m[i][i+1:n],x[i+1:]))/m[i][i]
 return x
def psd(a):
 """Exact Schur elimination incl. zero pivots, no tolerance."""
 n=len(a);m=[r[:] for r in a]
 assert all(m[i][j]==m[j][i] for i in range(n) for j in range(n))
 for i in range(n):
  assert m[i][i]>=0,(i,m[i][i])
  if not m[i][i]:
   assert all(m[j][i]==0 for j in range(i+1,n));continue
  for j in range(i+1,n):
   q=m[j][i]/m[i][i]
   for k in range(i+1,n):m[j][k]-=q*m[i][k]
mat,vec,ports,bounds=map(group,['matrix.csv','vectors.csv','ports.csv','bounds.csv'])
counts=collections.Counter();bytrial=collections.Counter();rows=[];checks=dirs=solves=0
for row in tab('summary.csv'):
 k,n,m,trial=[int(row[q]) for q in ('case','n','m','trial')]
 a=[[Q(0)]*n for _ in range(n)]
 for q in mat[k]:a[int(q['i'])][int(q['j'])]=f(q['value'])
 b=[[f(q['b']) for q in vec[k] if int(q['column'])==j] for j in range(m)]
 c=[[Q(0)]*m for _ in range(m)];z=[Q(0)]*m
 for q in ports[k]:
  i,j=int(q['i']),int(q['j']);c[i][j]=f(q['c']);z[i]=f(q['z'])
 status,sign=int(row['status']),int(row['sign']);assert status==0
 exact=[solve(a,v) for v in b];solves+=m
 K=[[dot(b[i],exact[j]) for j in range(m)] for i in range(m)]
 S=sub(c,K);L,U=([[Q(0)]*m for _ in range(m)] for _ in range(2))
 for q in bounds[k]:
  i,j=int(q['i']),int(q['j']);L[i][j],U[i][j]=f(q['lower']),f(q['upper'])
 psd(sub(S,L));psd(sub(U,S));checks+=2
 true=sq(S,z);lo,hi=f(row['probe_lower']),f(row['probe_upper'])
 assert lo<=sq(L,z)<=true<=sq(U,z)<=hi
 if sign==1:psd(S);checks+=1
 if sign==2:assert hi<0 and true<0
 for v in [[Q(rng.randint(-4,4)) for _ in range(m)] for _ in range(12)]:
  assert sq(L,v)<=sq(S,v)<=sq(U,v);dirs+=1
 counts[sign]+=1;bytrial[trial,sign]+=1
 rows.append([k,n,m,trial,row['delta'],sign,float(true),float(hi-lo)])
with (p/'independent.csv').open('w') as ff:
 wr=csv.writer(ff);wr.writerow(['case','n','m','trial','delta','sign','true_probe','probe_width']);wr.writerows(rows)
print(len(rows),'cases',dict(counts),dict(bytrial),checks,'exact PSD checks',dirs,'directions',solves,'exact rational solves')
