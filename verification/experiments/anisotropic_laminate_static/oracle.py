"""Independent exact binary-input rational linear-system reference.
Solve interface equations simultaneously by rational Gaussian elimination;
never use the native Schur-complement algorithm."""
import csv,sys,collections
from pathlib import Path
from fractions import Fraction as F
p=Path(sys.argv[1])
def f(x):return F(float(x))
def read(n):return list(csv.DictReader((p/n).open()))
def dot(a,b):return sum(x*y for x,y in zip(a,b))
def mat(r):
 a,b,c,d,e,g=(f(r[x])for x in ['k00','k11','k22','k01','k02','k12'])
 return [[a,d,e],[d,b,g],[e,g,c]]
def spd(k):
 return k[0][0]>0 and k[0][0]*k[1][1]-k[0][1]**2>0 and (k[0][0]*(k[1][1]*k[2][2]-k[1][2]**2)-k[0][1]*(k[0][1]*k[2][2]-k[1][2]*k[0][2])+k[0][2]*(k[0][1]*k[1][2]-k[1][1]*k[0][2]))>0
def solve(a,b):
 a=[row[:]+[y] for row,y in zip(a,b)];n=len(a)
 for j in range(n):
  z=next(i for i in range(j,n)if a[i][j]);a[j],a[z]=a[z],a[j]
  d=a[j][j];a[j]=[x/d for x in a[j]]
  for i in range(n):
   if i!=j:
    v=a[i][j];a[i]=[x-v*y for x,y in zip(a[i],a[j])]
 return [r[-1]for r in a]
def ref(k,w,n,g):
 N=len(k);A=[[F(0)]*(N+1)for _ in range(N+1)];b=[F(0)]*(N+1)
 for j,M in enumerate(k):
  A[j][j]=M[n][n];A[j][-1]=-F(1);b[j]=-sum(M[n][i]*g[i] for i in range(3)if i!=n)
 A[-1][:-1]=w;b[-1]=g[n];x=solve(A,b)
 gg=[];ff=[];ee=[]
 for j,M in enumerate(k):
  u=g[:];u[n]=x[j];v=[dot(row,u)for row in M];assert v[n]==x[-1]
  gg.append(u);ff.append(v);ee.append(dot(u,v))
 ga=[sum(w[j]*gg[j][i]for j in range(N))for i in range(3)]
 fa=[sum(w[j]*ff[j][i]for j in range(N))for i in range(3)]
 e=dot(g,fa);assert ga==g and e==dot(w,ee) and e>=0
 return gg,ff,ee,ga,fa,e
ph=collections.defaultdict(list);loc=collections.defaultdict(list)
for q in read('phases.csv'):ph[int(q['case'])].append(q)
for q in read('local.csv'):loc[int(q['case'])].append(q)
count=0;worst=0;absworst=0;out=[];ok=bad=0;phasechecks=0;range_reject=0
def check(a,b,scale):
 global count,worst,absworst
 count+=1;err=abs(a-b)
 rel=err/scale if scale else err
 assert rel<F('5e-12'),(case,float(a),float(b),float(rel))
 worst=max(worst,float(rel))
 if scale<=1:absworst=max(absworst,float(err))
 return float(rel)
for r in read('summary.csv'):
 case=int(r['case']);n=int(r['normal']);k=[mat(q)for q in ph[case]]
 w=[f(q['weight'])for q in ph[case]];w=[x/sum(w)for x in w]
 if not all(map(spd,k)):
  assert r['status']=='rejected';bad+=1;continue
 g=[f(r['g'+str(i)])for i in range(3)]
 gg,ff,ee,ga,fa,e=ref(k,w,n,g)
 if r['status']!='ok':
  # A valid SPD model may require an unrepresentable nonzero phase result.
  # Check exact rational witness rounds to zero rather than relabeling failure.
  assert 54<=case<60 and any(x!=0 and float(x)==0 for v in gg for x in v),(case,'valid rejected')
  range_reject+=1;continue
 ok+=1
 columns=[ref(k,w,n,[F(int(i==j))for i in range(3)])[4]for j in range(3)]
 E=list(map(list,zip(*columns)));assert spd(E)
 err=[]
 for i,j,label in [(0,0,'k00'),(1,1,'k11'),(2,2,'k22'),(0,1,'k01'),(0,2,'k02'),(1,2,'k12')]:
  assert E[i][j]==E[j][i]
  err.append(check(f(r[label]),E[i][j],max(abs(E[i][j]),min(E[i][i],E[j][j]))))
 for i in range(3):
  # For zero components, scale by total same-kind vector norm.
  err.append(check(f(r['f'+str(i)]),fa[i],abs(fa[i]) or max(map(abs,fa))))
  err.append(check(f(r['ag'+str(i)]),ga[i],abs(ga[i]) or max(map(abs,ga))))
  err.append(check(f(r['af'+str(i)]),fa[i],abs(fa[i]) or max(map(abs,fa))))
 for key in ['ee','ae']:err.append(check(f(r[key]),e,abs(e)))
 for j,q in enumerate(loc[case]):
  for i in range(3):
   err.append(check(f(q['g'+str(i)]),gg[j][i],abs(gg[j][i]) or max(map(abs,gg[j]))))
   err.append(check(f(q['f'+str(i)]),ff[j][i],abs(ff[j][i]) or max(map(abs,ff[j]))))
  err.append(check(f(q['e']),ee[j],abs(ee[j])));phasechecks+=1
 assert len(loc[case])==len(k)
 out.append([case,len(k),max(err),float(e),float(E[n][n])])
with (p/'independent.csv').open('w')as h:
 w=csv.writer(h);w.writerow(['case','phases','max_scaled_error','reference_energy','reference_normal_effective']);w.writerows(out)
print('cases',ok+bad+range_reject,'valid',ok,'invalid SPD rejected',bad,'range rejected',range_reject,'phase rows',phasechecks,'exact comparisons',count,'max scaled error',worst,'max absolute error when scale<=1',absworst)
