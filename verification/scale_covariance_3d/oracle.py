import csv,sys,math
from fractions import Fraction as F
import sympy as sp
rows=list(csv.reader(open(sys.argv[1])))
out=[];errs=0;maxm=maxc=maxa=0.;sol=0
E=[(0,1),(0,2),(0,3),(1,2),(1,3),(2,3)]
G={}
for shape in range(3):
 J=sp.Matrix([[1,sp.Rational(shape,8),sp.Rational(1,8)],[0,1,sp.Rational(shape,8)],[0,0,1]])
 v=J.det()/6
 g=[J.T.inv()*sp.Matrix(r) for r in [(-1,-1,-1),(1,0,0),(0,1,0),(0,0,1)]]
 curl=[2*g[i].cross(g[j]) for i,j in E]
 M=[];K=[]
 for i,j in E:
  mr=[];kr=[]
  for k,l in E:
   # Exact integral by reference barycentric moments.
   q=lambda a,b:v/(10 if a==b else 20)
   mr.append(q(i,k)*g[j].dot(g[l])-q(i,l)*g[j].dot(g[k])-q(j,k)*g[i].dot(g[l])+q(j,l)*g[i].dot(g[k]))
   kr.append(v*curl[E.index((i,j))].dot(curl[E.index((k,l))]))
  M.append(mr);K.append(kr)
 G[shape]=M,K
for r in rows:
 kind=r[0];L=float(r[1]);shape=int(r[2])
 if kind=="E": errs+=1;continue
 if kind=="S":
  assert r[3:6]==['1','1','1'],r
  te,ee,me,energy=map(float,r[6:10]);assert max(te,ee,me)<2e-8,r
  expected=2*8.8541878128e-12
  assert abs(energy/expected-1)<2e-10,r
  sol+=1;out.append([kind,L,shape,te,ee,me,energy/expected-1]);continue
 i,j=map(int,r[3:5]);a,b=map(float,r[5:7]);M,K=G[shape]
 if kind=="M":
  em=abs(a-float(M[i][j]));ec=abs(b-float(K[i][j]));maxm=max(maxm,em);maxc=max(maxc,ec)
  if max(em,ec)>1e-12:errs+=1
  out.append([kind,L,shape,i,j,em,ec])
 else:
  m=float(M[i%6][j%6]);k=float(K[i%6][j%6]);re=k/1.2-2.3**2*2*m;im=-2.3**2*.6*m
  ref=(re if i//6==j//6 else (-im if i<6 else im))
  ea=abs(a-ref);maxa=max(ea,maxa)
  if ea>1e-12:errs+=1
  out.append([kind,L,shape,i,j,ea])
with open(sys.argv[2],"w") as f:csv.writer(f).writerows(out)
print(f'rows={len(rows)} compared={len(out)} solver_cases={sol} failed={errs} mass_abs={maxm:.8g} curl_abs={maxc:.8g} block_abs={maxa:.8g}')
if len(sys.argv)>3: assert errs==0 and sol==18 and len(rows)==7038
