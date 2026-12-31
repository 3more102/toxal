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
checks=0;rows=[]
for r in tab('summary.csv'):
 if int(r['mesh'])!=2:continue
 c=int(r['case']);co=coefs[c];sigma=[q(a['sigma'])for a in co];k=[q(a['k'])for a in co];base=[q(a['base']) for a in co]
 aa=fields[c];vr,tr,w,z,y=([q(a[key]) for a in aa]for key in ('V_trial','T_trial','w','zdual','ydual'))
 A=assembly(sigma);B=assembly(k);Ae=reduce(A,e);Bt=reduce(B,t)
 for M,name in [(Ae,'alphaE'),(Bt,'alphaT')]:
  lam=q(r[name]);ldlt([[x-(lam if i==j else 0)for j,x in enumerate(row)]for i,row in enumerate(M)]);checks+=1
 V=vr.copy();rhs=[-sum(A[i][j]*V[j]for j in ef)for i in e]
 for i,v in zip(e,solve(Ae,rhs)):V[i]=v
 rhs=load([a+b*geo[0] for a,b,geo in zip(power(sigma,V),base,geom)])
 T=[Q(0)for _ in P]
 for i,v in zip(t,solve(Bt,[rhs[i]for i in t])):T[i]=v
 truth=dot(w,T);trial=dot(w,tr)
 for pre in ('naive_','one_','two_',''):
  assert q(r[pre+'lo'])<=truth<=q(r[pre+'hi']),(c,pre,float(truth),r[pre+'lo'],r[pre+'hi']);checks+=1
 assert q(r['trial_lo'])<=trial<=q(r['trial_hi']);checks+=1
 assert abs(truth-q(r['corrected']))<=q(r['radius']);checks+=1
 assert int(r['status'])==(0 if q(r['radius'])<=q(r['tolerance']) else 1);checks+=1
 ell=[Q(0)for _ in P]
 for a,(vol,g),sig in zip(cells,geom,sigma):
  avg=sum(z[v]for v in a)/4
  grad=[sum(vr[u]*g[i][j]for i,u in enumerate(a))for j in range(3)]
  for i,v in enumerate(a):ell[v]+=2*avg*sig*vol*dot(grad,g[i])
 rz=sub(mv(B,z),w);ry=sub(mv(A,y),ell)
 assert sum(rz[i]**2 for i in t)<=q(r['rZ'])**2;checks+=1
 assert sum(ry[i]**2 for i in e)<=q(r['rY'])**2;checks+=1
 ev=sub(V,vr);et=sub(T,tr);qe=sum((sum(z[v]for v in a)/4)*p for a,p in zip(cells,power(sigma,ev)))
 assert abs(dot([rz[i]for i in t],[et[i]for i in t]))<=q(r['rem_t']);checks+=1
 assert abs(dot([ry[i]for i in e],[ev[i]for i in e]))<=q(r['rem_lin']);checks+=1
 assert abs(qe)<=q(r['rem_quad']);checks+=1
 rows.append([c,float(truth),float(abs(truth-q(r['corrected']))),r['radius']])
with open(out/'exact-rational.csv','w')as f:
 writer=csv.writer(f);writer.writerow(['case','exact_functional_float_view','exact_corrected_error_float_view','native_upper']);writer.writerows(rows)
print('Exact rational cases',len(rows),'strict inequalities/LDL/status checks',checks)
