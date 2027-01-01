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
mat,vec,bounds=map(group,['matrix.csv','vectors.csv','bounds.csv'])
rows=[];checks=0;dirs=0;count=collections.Counter();dup=[]
for row in tab('summary.csv'):
 k=int(row['case']);n=int(row['n']);m=int(row['m']);mode=int(row['mode'])
 a=[[Q(0)]*n for _ in range(n)]
 for q in mat[k]:a[int(q['i'])][int(q['j'])]=f(q['value'])
 b=[[f(q['b']) for q in vec[k] if int(q['column'])==j] for j in range(m)]
 x=[[f(q['x']) for q in vec[k] if int(q['column'])==j] for j in range(m)]
 w=[f(q['w']) for q in vec[k] if int(q['column'])==0]
 d=[a[i][i]-sum(abs(a[i][j])*w[j]/w[i] for j in range(n) if j!=i) for i in range(n)]
 status=int(row['status']);count[status]+=1
 if status:
  assert status==1 and min(d)<=0 and not bounds[k]
  rows.append([k,n,m,mode,status,0,0,0,0]);continue
 assert min(d)>0 and 0<f(row['min_diagonal'])<=min(d)
 exact=[solve(a,v) for v in b]
 K=[[dot(b[i],exact[j]) for j in range(m)] for i in range(m)]
 R=[[v-q for v,q in zip(b[i],mv(a,x[i]))] for i in range(m)]
 C=[[dot(x[i],b[j])+dot(x[j],R[i]) for j in range(m)] for i in range(m)]
 G=[[sum(R[i][v]*R[j][v]/d[v] for v in range(n)) for j in range(m)] for i in range(m)]
 L,U,V=([ [Q(0)]*m for _ in range(m)] for _ in range(3))
 for q in bounds[k]:
  i,j=int(q['i']),int(q['j'])
  L[i][j],U[i][j],V[i][j]=f(q['lower']),f(q['upper']),f(q['residual_upper'])
 for z in (K,sub(C,L),sub(U,add(C,G)),sub(V,G),sub(K,L),sub(U,K),sub(K,C)):
  psd(z);checks+=1
 vectors=[[Q(i==j) for i in range(m)] for j in range(m)]
 vectors += [[Q(rng.randint(-3,3)) for i in range(m)] for _ in range(12)]
 v=[Q(0)]*m;v[0]=1;v[1]=-1;vectors.append(v)
 maxerr=Q(0)
 for v in vectors:
  exactg=sq(K,v);lower=sq(L,v);upper=sq(U,v)
  assert lower<=exactg<=upper and sq(V,v)>=sq(sub(K,C),v)
  dirs+=1;maxerr=max(maxerr,upper-lower)
 v=[Q(0)]*m;v[0]=1;v[1]=-1
 naive=m*sum(v[i]*v[i]*G[i][i] for i in range(m))
 correlated=sq(V,v)
 if mode==3:
  assert sq(K,v)==0 and naive>=0 and correlated>=0
  dup.append((float(naive),float(correlated)))
 rows.append([k,n,m,mode,status,float(maxerr),float(naive),float(correlated),float(sq(K,v))])
with (p/'independent.csv').open('w') as ff:
 wr=csv.writer(ff);wr.writerow(['case','n','m','mode','status','max_directional_width','naive_residual_upper_pair','correlated_residual_upper_pair','pair_exact_goal']);wr.writerows(rows)
print(len(rows),'cases',dict(count),checks,'exact PSD checks',dirs,'exact directional checks',sum(int(r[2]) for r in rows if r[4]==0),'exact rational solve columns')
print('duplicate-column directions',len(dup),'max correlated upper',max(v for _,v in dup),'min naive upper',min(v for v,_ in dup))
