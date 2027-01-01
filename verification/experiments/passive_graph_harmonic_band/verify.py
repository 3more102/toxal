import csv,sys,itertools,math
from fractions import Fraction as F
import numpy as np
from scipy.linalg import solve

def model(k,n):
 c=[F(1+(k+2*i)%4) for i in range(n)];s=[F(0 if k%4==0 else 1+(k+i)%5,2) for i in range(n)];f=[F((k+2*i)%7-3,4) for i in range(n)]+[F((2*k+i)%7-3,8) for i in range(n)]
 a=[[F(0) for _ in range(n)] for _ in range(n)]
 for i in range(n):a[i][i]=s[i]
 edges=[(i-1,i,F(1+(k+i)%5,4)) for i in range(1,n)]
 if n>2 and k%3==1:edges.append((0,n-1,F(1,8)))
 for i,j,g in edges:a[i][i]+=g;a[j][j]+=g;a[i][j]-=g;a[j][i]-=g
 return c,a,f

def matrix(c,a,t):
 n=len(c);b=[[F(0) for _ in range(2*n)] for _ in range(2*n)]
 for i in range(n):b[i][:n]=a[i];b[n+i][n:]=a[i];b[i][n+i]=-t*c[i];b[n+i][i]=t*c[i]
 return b

def exact(a,b):
 a=[r[:]+[v] for r,v in zip(a,b)];n=len(a)
 for i in range(n):
  j=next(j for j in range(i,n) if a[j][i]);a[i],a[j]=a[j],a[i];d=a[i][i];a[i]=[v/d for v in a[i]]
  for j in range(i+1,n):
   d=a[j][i]
   if d:a[j]=[x-d*y for x,y in zip(a[j],a[i])]
 x=[F(0)]*n
 for i in reversed(range(n)):x[i]=a[i][-1]-sum(a[i][j]*x[j] for j in range(i+1,n))
 return x

def psd(c,a,r):
 b=[q[:] for q in a];n=len(c)
 for i in range(n):b[i][i]-=r*c[i]
 for i in range(n):
  d=b[i][i];assert d>=0
  if d==0:assert all(b[j][i]==0 for j in range(i+1,n));continue
  for j in range(i+1,n):
   for k in range(i+1,n):b[j][k]-=b[j][i]*b[k][i]/d

def in_mag(lo,hi,sq):assert 0<=lo<=hi and lo*lo<=sq<=hi*hi,(lo,hi,sq)

def read(row,key):return F(float(row[key]))
results=cert=wide=withheld=cover_cells=cert_cells=proofs=sample_fields=center_fields=global_checks=dense_checks=0;maxwidth=0.;maxsolves=0;maxwork=0;maxlooseness=0.;scalar=0
for k,rows in itertools.groupby(csv.DictReader(open(sys.argv[1])),key=lambda r:int(r['case'])):
 rows=list(rows);r=[x for x in rows if x['kind']=='result'];n=int(r[0]['n']);c,a,f=model(k,n);s=int(r[0]['status']);results+=1;cert+=s==0;wide+=s==1;withheld+=s not in (0,1);maxsolves=max(maxsolves,int(r[0]['solves']));maxwork=max(maxwork,int(r[0]['work']));cells=[list(q) for _,q in itertools.groupby([x for x in rows if x['kind']=='cell'],key=lambda v:v['cell'])];assert len(cells)>0 and len(cells)*2-1==int(r[0]['solves']);cover_cells+=len(cells);assert read(cells[0][0],'lo')==read(r[0],'lo') and read(cells[-1][0],'hi')==read(r[0],'hi')
 for j,g in enumerate(cells):
  assert len(g)==n
  if j:assert read(cells[j-1][0],'hi')==read(g[0],'lo')
  if not int(g[0]['certified']):assert s not in (0,1);continue
  cert_cells+=1;lo,hi,t=[read(g[0],v) for v in ['lo','hi','center']];z=[read(v,'real') for v in g]+[read(v,'imag') for v in g];b=matrix(c,a,t);res=[f[i]-sum(b[i][j]*z[j] for j in range(2*n)) for i in range(2*n)];p=sum(res[i]**2/c[i%n] for i in range(2*n));q=max(t-lo,hi-t)**2*sum(c[i%n]*z[i]**2 for i in range(2*n));R=read(g[0],'center_r');rate=read(g[0],'rate');sig=read(g[0],'sigma');E=read(g[0],'weighted');assert R*R>=p and sig==max(lo,rate) and sig>0
  if rate>0:psd(c,a,rate)
  # Exact algebraic proof of E*sig >= sqrt(p)+sqrt(q), no rounding of square roots.
  k2=(E*sig)**2-p-q;assert k2>=0 and k2*k2>=4*p*q;proofs+=1
  # Verify the advertised magnitude interval encloses the whole complex-radius
  # ball guaranteed by E/sqrt(c): high>=sqrt(z²)+err, low<=sqrt(z²)-err or zero.
  for i,v in enumerate(g):
   mag2=z[i]**2+z[n+i]**2;err2=E*E/c[i];ml,mh=read(v,'maglo'),read(v,'maghi');u=mh*mh-mag2-err2;assert u>=0 and u*u>=4*mag2*err2
   if ml>0:
    u=mag2-ml*ml-err2;assert u>=0 and u*u>=4*ml*ml*err2
   maxwidth=max(maxwidth,float(mh-ml))
  for ix,w in enumerate(sorted({lo,t,hi,(lo+t)/2,(hi+t)/2})):
   m=matrix(c,a,w);x=exact(m,f);err=sum(c[i%n]*(x[i]-z[i])**2 for i in range(2*n));assert E*E>=err
   if ix==0:
    xx=solve(np.array(m,float),np.array(f,float));assert np.linalg.norm(xx-np.array(x,float),np.inf)<1e-10*max(1.,np.linalg.norm(xx,np.inf));dense_checks+=1
   for i,v in enumerate(g):
    mag2=x[i]**2+x[n+i]**2;in_mag(read(v,'maglo'),read(v,'maghi'),mag2);sample_fields+=1
    if w==t:in_mag(read(v,'centerlo'),read(v,'centerhi'),mag2);center_fields+=1
  if q>0:maxlooseness=max(maxlooseness,float(E*sig)/math.sqrt(float(q)))
 if s in (0,1):
  for i,v in enumerate(r):
   g=[q[i]for q in cells];assert read(v,'minlo')==min(read(x,'maglo') for x in g);assert read(v,'minhi')==min(read(x,'centerhi') for x in g);assert read(v,'maxlo')==max(read(x,'centerlo') for x in g);assert read(v,'maxhi')==max(read(x,'maghi') for x in g);global_checks+=4
   if n==1:
    f2=f[0]**2+f[1]**2;lo=read(v,'lo');hi=read(v,'hi');a0=a[0][0];in_mag(read(v,'minlo'),read(v,'minhi'),f2/(a0*a0+(hi*c[0])**2));in_mag(read(v,'maxlo'),read(v,'maxhi'),f2/(a0*a0+(lo*c[0])**2));scalar+=2
assert results==24 and withheld>=1 and cert+wide+withheld==24
print(f'{results} bands, {cert} target certified, {wide} wide certified, {withheld} withheld; {cover_cells} leaves/{cert_cells} certified, {proofs} exact whole-cell resolvent inequalities, {sample_fields} exact sampled component checks, {center_fields} exact center checks, {global_checks} aggregation checks, {scalar} analytic scalar extrema checks, {dense_checks} SciPy comparisons; max cell width {maxwidth:.12g}, max solves {maxsolves}, max counted solve work {maxwork}, max weighted slack ratio {maxlooseness:.12g}')
