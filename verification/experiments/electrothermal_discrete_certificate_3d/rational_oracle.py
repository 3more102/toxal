# Exact rational checks of the represented binary64 inputs for the N=2 mesh.
# Unlike the sparse reference, all inequalities are compared without sqrt
# or floating accumulation. Verifies actual state and energy bounds, load
# propagation, residual brackets and coercivity by positive exact LDL.
import csv,sys,collections
from pathlib import Path
from fractions import Fraction as Q
p=Path(sys.argv[1]);out=Path(sys.argv[2]);out.mkdir(exist_ok=True,parents=True)
def tab(n):return list(csv.DictReader(open(p/n)))
def group(n,key):d=collections.defaultdict(list);[d[int(r[key])].append(r)for r in tab(n)];return d
q=lambda t:Q.from_float(float(t))
def dot(a,b):return sum((x*y for x,y in zip(a,b)),Q(0))
def cross(a,b):return [a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]]
def sub(a,b):return [x-y for x,y in zip(a,b)]
def mv(A,x):return [dot(r,x)for r in A]
def ldlt(A):
 n=len(A);L=[[Q(0)for _ in range(n)]for _ in range(n)];D=[]
 for i in range(n):
  for j in range(i):L[i][j]=(A[i][j]-sum(L[i][k]*L[j][k]*D[k]for k in range(j)))/D[j]
  di=A[i][i]-sum(L[i][k]*L[i][k]*D[k]for k in range(i));assert di>0;D.append(di);L[i][i]=Q(1)
 return L,D
def solve(A,b):
 L,D=ldlt(A);n=len(b);y=[Q(0)]*n;z=y.copy()
 for i in range(n):y[i]=b[i]-sum(L[i][j]*y[j]for j in range(i))
 y=[a/b for a,b in zip(y,D)]
 for i in reversed(range(n)):z[i]=y[i]-sum(L[j][i]*z[j]for j in range(i+1,n))
 return z
ns=group('nodes.csv','mesh')[2];cs=group('cells.csv','mesh')[2];fields=group('fields.csv','case');coefs=group('coefficients.csv','case')
P=[[q(r[k])for k in ('x','y','z')]for r in ns];cells=[[int(r[k])for k in ('a','b','c','d')]for r in cs];ef=[i for i,r in enumerate(ns)if int(r['ef'])];tf=[i for i,r in enumerate(ns)if int(r['tf'])];e=[i for i in range(len(P))if i not in ef];t=[i for i in range(len(P))if i not in tf]
geom=[]
for a in cells:
 v=[sub(P[j],P[a[0]])for j in a[1:]];bc,ca,ab=cross(v[1],v[2]),cross(v[2],v[0]),cross(v[0],v[1]);det=dot(v[0],bc)
 g=[[x/det for x in z]for z in (bc,ca,ab)];g.insert(0,[-sum(z[k]for z in g)for k in range(3)])
 geom.append((abs(det)/6,g))
def assembly(k):
 A=[[Q(0)for _ in P]for _ in P]
 for a,(vol,g),ki in zip(cells,geom,k):
  for i,u in enumerate(a):
   for j,v in enumerate(a):A[u][v]+=ki*vol*dot(g[i],g[j])
 return A
def load(powers):
 out=[Q(0)for _ in P]
 for a,val in zip(cells,powers):
  for u in a:out[u]+=val/4
 return out
def power(sigma,V):
 powers=[]
 for a,(vol,g),k in zip(cells,geom,sigma):
  grad=[sum(V[u]*g[i][j]for i,u in enumerate(a))for j in range(3)]
  powers.append(k*vol*dot(grad,grad))
 return powers
def reduce(A,ix):return [[A[i][j]for j in ix]for i in ix]
checks=0;rows=[];cache={}
for r in tab('summary.csv'):
 if int(r['mesh'])!=2:continue
 c=int(r['case']);pt=int(r['point']);co=coefs[c];sigma=[q(a['sigma'])for a in co];k=[q(a['k'])for a in co];base=[q(a['base']) for a in co]
 aa=fields[c];vr=[q(a['V_trial'])for a in aa];tr=[q(a['T_trial'])for a in aa]
 A=assembly(sigma);B=assembly(k);Ae=reduce(A,e);Bt=reduce(B,t)
 # Exact rational LDL verifies the claimed lower eigenvalue bounds.
 for M,name in [(Ae,'lambdaE'),(Bt,'lambdaT')]:
  lam=q(r[name]);M0=[[x-(lam if i==j else 0)for j,x in enumerate(row)]for i,row in enumerate(M)]
  ldlt(M0);checks+=1
 basepower=[v*geo[0]for v,geo in zip(base,geom)]
 if pt not in cache:
  V=[Q(0)for _ in P]
  for i in ef:V[i]=vr[i]
  rhs=[-sum(A[i][j]*V[j]for j in ef)for i in e]
  for i,v in zip(e,solve(Ae,rhs)):V[i]=v
  jp=power(sigma,V);jload=load(jp);rhs=load([a+b for a,b in zip(jp,basepower)])
  T=[Q(0)for _ in P]
  for i,v in zip(t,solve(Bt,[rhs[i]for i in t])):T[i]=v
  cache[pt]=V,T,jp,jload,rhs
 V,T,jp,jload,rhs=cache[pt]
 er=mv(A,vr);trialpower=power(sigma,vr);trialload=load(trialpower);trialrhs=load([a+b for a,b in zip(trialpower,basepower)])
 rt=sub(mv(B,tr),trialrhs);rtrue=sub(mv(B,tr),rhs)
 ev=sub(vr,V);et=sub(tr,T);errload=sub(trialload,jload)
 actual_squared={'rE':sum(er[i]**2 for i in e),'Vbound':dot(ev,ev),'Ebound':dot(ev,mv(A,ev)),
   'joule_load':sum(errload[i]**2 for i in t),'rT':sum(rt[i]**2 for i in t),
   'coupled_rT':sum(rtrue[i]**2 for i in t),'Tbound':dot(et,et),'Tenergy':dot(et,mv(B,et))}
 for name,val in actual_squared.items():assert val<=q(r[name])**2,(c,name,float(val),float(q(r[name])**2));checks+=1
 for name,val in [('Pupper',sum(trialpower)),('joule_l1',sum(abs(x-y)for x,y in zip(jp,trialpower)))]:
  assert val<=q(r[name]),(c,name,float(val),float(q(r[name])));checks+=1
 within=int(r['cert_status'])==0
 if within:
  assert actual_squared['Vbound']<=q(r['Vtol'])**2 and actual_squared['Tbound']<=q(r['Ttol'])**2;checks+=2
 rows.append([c,int(r['variant']),pt,int(within),float(actual_squared['Vbound']),float(actual_squared['Tbound'])])
with open(out/'rational.csv','w')as f:
 w=csv.writer(f);w.writerow(['case','variant','point','within','exact_voltage_error_squared','exact_temperature_error_squared']);w.writerows(rows)
print('Exact Fraction binary64-input cases',len(rows),'exact inequality/LDL/acceptance checks',checks)
