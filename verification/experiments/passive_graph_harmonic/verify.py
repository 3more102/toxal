import csv,sys,math,itertools
from fractions import Fraction as F
import numpy as np
from scipy.linalg import solve,eigvalsh

def model(k,n):
 c=[F(math.ldexp(1+(k+3*i)%7,k%5-2)) for i in range(n)]
 s=[F(0 if k%4==0 else math.ldexp((k+i)%5+1,i%3-2)) for i in range(n)]
 f=[F((k+2*i)%7-3,4) for i in range(n)]+[F((2*k+i)%7-3,8) for i in range(n)]
 a=[[F(0) for _ in range(n)] for _ in range(n)]
 for i in range(n):a[i][i]=s[i]
 edges=[(i-1,i,F(math.ldexp(1+(i+2*k)%7,(i+k)%5-2))) for i in range(1,n) if not(k%3==0 and i==n//2)]
 if n>2 and k%3==1:edges.append((0,n-1,F(1,8)))
 for i,j,g in edges:a[i][i]+=g;a[j][j]+=g;a[i][j]-=g;a[j][i]-=g
 return c,a,f

def real_system(c,a,t):
 n=len(c);b=[[F(0) for _ in range(2*n)] for _ in range(2*n)]
 for i in range(n):
  b[i][:n]=a[i];b[n+i][n:]=a[i];b[i][n+i]=-t*c[i];b[n+i][i]=t*c[i]
 return b

def exact_solve(a,b):
 a=[r[:]+[v] for r,v in zip(a,b)];n=len(a)
 for i in range(n):
  j=next(j for j in range(i,n) if a[j][i]);a[i],a[j]=a[j],a[i];d=a[i][i];a[i]=[v/d for v in a[i]]
  for j in range(i+1,n):
   d=a[j][i]
   if d:a[j]=[x-d*y for x,y in zip(a[j],a[i])]
 x=[F(0)]*n
 for i in reversed(range(n)):x[i]=a[i][-1]-sum(a[i][j]*x[j] for j in range(i+1,n))
 return x

runs=abstain=fields=weighted=rate_checks=0; max_error=max_bound=max_ratio=max_resratio=0.; max_work=0
for (k,t),group in itertools.groupby(csv.DictReader(open(sys.argv[1])),key=lambda r:(int(r['case']),float(r['frequency']))):
 rows=list(group);r=rows[0];n=int(r['n']);c,a,f=model(k,n)
 if int(r['status'])!=0:
  assert int(r['status'])==1 and t==0 and k%4==0 and len(rows)==1;abstain+=1;continue
 assert len(rows)==n;runs+=1
 b=real_system(c,a,F(t));z=[F(float(r['real'])) for r in rows]+[F(float(r['imag'])) for r in rows];x=exact_solve(b,f)
 res=[f[i]-sum(b[i][j]*z[j] for j in range(2*n)) for i in range(2*n)];rsq=sum(res[i]**2/c[i%n] for i in range(2*n));esq=sum((z[i]-x[i])**2*c[i%n] for i in range(2*n));
 R=F(float(r['residual_upper']));E=F(float(r['weighted_upper']));lam=F(float(r['rate_lower']));sigma=F(float(r['singular_lower']));assert R*R>=rsq and E*E>=esq and E*sigma>=R and sigma==max(lam,abs(F(t)));weighted+=1
 if lam>0:
  # Exact LDL positivity of L-lambda C, permitting a zero semidefinite pivot only if entire remaining row vanishes.
  m=[rr[:] for rr in a]
  for i in range(n):m[i][i]-=lam*c[i]
  for i in range(n):
   d=m[i][i];assert d>=0
   if d==0:assert all(m[i][j]==0 for j in range(i+1,n));continue
   for j in range(i+1,n):
    for l in range(i+1,n):m[j][l]-=m[j][i]*m[i][l]/d
  rate_checks+=1
 if rsq>0:max_resratio=max(max_resratio,float(R)/math.sqrt(float(rsq)))
 if esq>0:max_ratio=max(max_ratio,float(E)/math.sqrt(float(esq)))
 ref=solve(np.array(b,float),np.array(f,float));assert np.linalg.norm(ref-np.array(x,float),np.inf)<1e-9*max(1.,np.linalg.norm(ref,np.inf));
 for i,row in enumerate(rows):
  B=F(float(row['component_upper']));err=(z[i]-x[i])**2+(z[n+i]-x[n+i])**2;assert B*B>=err;fields+=1;max_error=max(max_error,math.sqrt(float(err)));max_bound=max(max_bound,float(B))
 max_work=max(max_work,int(r['work']))
assert runs==276 and abstain==12
print(f'{runs} certified harmonic solves, {abstain} ungrounded DC abstentions, {fields} exact complex component checks, {weighted} exact weighted residual/error inequalities, {rate_checks} rational PSD rate checks, {runs} independent SciPy solutions; max component error {max_error:.12g}, max component bound {max_bound:.12g}, max weighted looseness {max_ratio:.12g}, max residual looseness {max_resratio:.12g}, max counted work {max_work}')
