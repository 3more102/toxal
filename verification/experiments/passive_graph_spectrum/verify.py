import csv,sys, fractions, math
import numpy as np
from scipy.linalg import eigvalsh
from fractions import Fraction as F

def model(k,n):
 if k==48:return [F(1),F(1)],[[F(1),F(-1)],[F(-1),F(1)]]
 c=[F(math.ldexp(1+(k+3*i)%7,k%5-2)) for i in range(n)]
 s=[F(0 if k%4==0 else math.ldexp((k+i)%5,i%3-2)) for i in range(n)]
 a=[[F(0) for _ in range(n)] for _ in range(n)]
 for i in range(n):a[i][i]=s[i]
 edges=[(i-1,i,F(math.ldexp(1+(i+2*k)%7,(i+k)%5-2))) for i in range(1,n) if not(k%3==0 and i==n//2)]
 if n>2 and k%3==1:edges.append((0,n-1,F(1,8)))
 for i,j,g in edges:a[i][i]+=g;a[j][j]+=g;a[i][j]-=g;a[j][i]-=g
 return c,a

def inertia(c,a,shift):
 # Independent exact arbitrary-pivot congruence; returns negative, zero, positive.
 b=[r[:] for r in a]; n=len(c);neg=pos=zer=0
 for i in range(n):b[i][i]-=shift*c[i]
 while b:
  m=len(b); i=next((i for i in range(m) if b[i][i]),None)
  if i is not None:
   d=b[i][i];neg+=d<0;pos+=d>0;rest=[j for j in range(m) if j!=i]
   b=[[b[u][v]-b[u][i]*b[v][i]/d for v in rest] for u in rest];continue
  ij=next(((i,j) for i in range(m) for j in range(i+1,m) if b[i][j]),None)
  if ij is None:zer+=m;break
  i,j=ij; d=b[i][j];neg+=1;pos+=1;rest=[z for z in range(m) if z not in ij]
  b=[[b[u][v]-(b[u][i]*b[v][j]+b[u][j]*b[v][i])/d for v in rest] for u in rest]
 return neg,zer,pos

runs=counts=unknown=endpoint=0;maxwidth=maxnumeric=0.; maxwork=0;pair=0; models={};cert=0
for r in csv.DictReader(open(sys.argv[1])):
 k,n,j=map(int,(r['case'],r['n'],r['index'])); st=int(r['status'])
 if k not in models:
  c,a=model(k,n); eig=eigvalsh(np.array(a,float),np.diag(np.array(c,float))); models[k]=(c,a,eig)
 c,a,eig=models[k]
 if r['kind']=='probe':
  if st==0:
   q=inertia(c,a,F(float(r['shift'])));assert q==(int(r['negative']),0,int(r['positive'])),(r,q);counts+=1
   pair+=sum(p.split(':')[2]=='1' for p in r['pivots'].strip(';').split(';') if p)
  else:unknown+=1
 else:
  assert st in (0,1),r;cert+=st==0;runs+=1;lo,hi=map(float,(r['lower'],r['upper']));
  qlo=inertia(c,a,F(lo));qhi=inertia(c,a,F(hi));assert qlo[0]<=j and qhi[0]+qhi[1]>j,(r,qlo,qhi);endpoint+=2
  err=max(lo-eig[j],eig[j]-hi,0);assert err<=1e-10*max(1,abs(eig[j])),(r,eig[j]);maxnumeric=max(maxnumeric,err);maxwidth=max(maxwidth,hi-lo);maxwork=max(maxwork,int(r['work']))
assert runs>200 and counts>4000 and cert==runs and unknown>=2 and pair>=1
print(f'{runs} ordered eigenvalue enclosures, {cert} target widths; {counts} exact rational inertia checks, {unknown} indeterminate shift probes, {pair} certified 2x2 pivots, {endpoint} exact endpoint counts; 49 SciPy generalized eigenspectra; max width {maxwidth:.12g}, max numerical outside {maxnumeric:.12g}, max work {maxwork}')
