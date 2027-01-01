import csv,sys,math,itertools
from fractions import Fraction as F
import numpy as np
from scipy.linalg import solve

def model(k,n):
 c=[F(math.ldexp(1+(k+3*i)%7,k%5-2)) for i in range(n)];s=[F(0 if k%4==0 else math.ldexp((k+i)%5+1,i%3-2)) for i in range(n)];f=[F((k+2*i)%7-3,4) for i in range(n)]+[F((2*k+i)%7-3,8) for i in range(n)];g=[F((2*k+3*i)%5-2,2) for i in range(n)]+[F((k+i)%5-2,4) for i in range(n)]
 a=[[F(0) for _ in range(n)] for _ in range(n)]
 for i in range(n):a[i][i]=s[i]
 edges=[(i-1,i,F(math.ldexp(1+(i+2*k)%7,(i+k)%5-2))) for i in range(1,n) if not(k%3==0 and i==n//2)]
 if n>2 and k%3==1:edges.append((0,n-1,F(1,8)))
 for i,j,v in edges:a[i][i]+=v;a[j][j]+=v;a[i][j]-=v;a[j][i]-=v
 return c,a,f,g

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

def dot(g,z):
 n=len(g)//2;return sum(g[i]*z[i]+g[n+i]*z[n+i] for i in range(n)),sum(g[i]*z[n+i]-g[n+i]*z[i] for i in range(n))

def sq(x):return sum(v*v for v in x)
def D(r,k):return F(float(r[k]))
def box(r,k):return D(r,k+'_rl'),D(r,k+'_ru'),D(r,k+'_il'),D(r,k+'_iu')
def contains(b,x):assert b[0]<=x[0]<=b[1] and b[2]<=x[1]<=b[3],(b,x)
def width(b):return max(b[1]-b[0],b[3]-b[2])
count=abstain=checks=improved=quadratic=0;maxwidth=maxdirect=maxratio=maxremainder=maxerr=0.
for (k,w),rows in itertools.groupby(csv.DictReader(open(sys.argv[1])),key=lambda r:(int(r['case']),float(r['w']))):
 rows=list(rows);r=rows[0];n=int(r['n']);c,a,f,g=model(k,n)
 if int(r['status'])!=0:assert int(r['status'])==1 and w==0 and k%4==0;abstain+=1;continue
 count+=1;assert len(rows)==n;z=[D(q,'zr')for q in rows]+[D(q,'zi')for q in rows];y=[D(q,'yr')for q in rows]+[D(q,'yi')for q in rows];b=matrix(c,a,F(w));x=exact(b,f);adj=exact(matrix(c,a,-F(w)),g);res=[f[i]-sum(b[i][j]*z[j] for j in range(2*n))for i in range(2*n)];p=dot(g,z);d=dot(y,res);true=dot(g,x);delta=(true[0]-p[0],true[1]-p[1]);rem=(delta[0]-d[0],delta[1]-d[1]);R,E,Y,De,Re=[D(r,key) for key in ('primal_res','primal_err','adjoint_err','direct_err','remainder')]
 assert R*R>=sum(res[i]**2/c[i%n] for i in range(2*n));assert E*E>=sum((x[i]-z[i])**2*c[i%n] for i in range(2*n));assert Y*Y>=sum((adj[i]-y[i])**2*c[i%n] for i in range(2*n));assert De*De>=sq(delta) and Re*Re>=sq(rem) and Re>=R*Y
 assert De*De>=E*E*sum(g[i]**2/c[i%n] for i in range(2*n))
 contains(box(r,'center'),p);contains(box(r,'corr'),d)
 for tag in ('direct','corrected','inter'):contains(box(r,tag),true);checks+=1
 di,co,it=map(lambda t:box(r,t),('direct','corrected','inter'));assert it==(max(di[0],co[0]),min(di[1],co[1]),max(di[2],co[2]),min(di[3],co[3]));wd,wi=width(di),width(it);improved+=wi<wd;quadratic+=Re<De
 if wi>0:maxratio=max(maxratio,float(wd/wi))
 maxwidth=max(maxwidth,float(wi));maxdirect=max(maxdirect,float(wd));maxremainder=max(maxremainder,float(Re));maxerr=max(maxerr,math.sqrt(float(sq(rem))))
 xx=solve(np.array(b,float),np.array(f,float));assert np.linalg.norm(xx-np.array(x,float),np.inf)<1e-9*max(1.,np.linalg.norm(xx,np.inf))
assert count==180 and abstain==12
print(f'{count} certified goals, {abstain} ungrounded DC abstentions, {checks} exact goal rectangles, {count} exact primal/adjoint energy and corrected error proofs, {count} SciPy solves, {improved} tighter intersections, {quadratic} smaller adjoint remainder radii; max direct width {maxdirect:.12g}, max intersection width {maxwidth:.12g}, max width improvement {maxratio:.12g}, max remainder upper {maxremainder:.12g}, max exact remainder {maxerr:.12g}')
