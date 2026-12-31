"""Independent 1D Galerkin reference using affine Lagrange interpolation,
Gauss-Legendre quadrature, scipy sparse direct solution and analytic errors."""
import csv,sys,pathlib,collections
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve
from scipy.linalg import eigvalsh
from numpy.polynomial.legendre import leggauss
d=pathlib.Path(sys.argv[1])
def read(n):return list(csv.DictReader(open(d/n)))
groups=collections.defaultdict(list)
for row in read("nodes.csv"):groups[row["id"]].append(row)
L=.8;k=2.5
def exact(c,x):
 t=x/L
 if c==0:return 2+.5*t+t*(1-t),(.5+1-2*t)/L
 if c==1:return 1+2*t+t*t*(1-t)**2,(2+2*t-6*t*t+4*t**3)/L
 return .3+.7*t+np.sin(np.pi*t),(.7+np.pi*np.cos(np.pi*t))/L
def source(c,x):
 t=x/L
 if c==0:return np.full_like(x,2*k/L**2)
 if c==1:return -k/L**2*(2-12*t+12*t*t)
 return k*np.pi**2/L**2*np.sin(np.pi*t)
def basis(order,t):
 # Independent Vandermonde basis coefficients and explicit derivatives.
 z=np.linspace(0,1,order+1);coef=np.linalg.inv(np.vander(z,order+1,increasing=True))
 V=np.vander(t,order+1,increasing=True);D=np.zeros_like(V)
 for i in range(1,order+1):D[:,i]=i*t**(i-1)
 return V@coef,D@coef
def quad(p):
 t,w=leggauss(p);return (t+1)/2,w/2
out=[]
for row in read("summary.csv"):
 key=row["id"];c=int(row["case"]);n=int(row["elements"]);mode=int(row["method"]);p=1 if mode==0 else 2
 x=np.array([float(z["x"]) for z in groups[key]]);u=np.array([float(z["u"]) for z in groups[key]])
 h=L/n;N=p*n+1;assert len(x)==N and np.max(abs(x-np.linspace(0,L,N)))<1e-15
 t,w=quad(p+1);phi,dp=basis(p,t);Ke=(k/h)*(dp.T*w)@dp
 idx=np.arange(n)[:,None]*p+np.arange(p+1);A=coo_matrix((np.tile(Ke.ravel(),n),(np.repeat(idx,p+1,axis=1).ravel(),np.tile(idx,(1,p+1)).ravel())),shape=(N,N)).tocsr()
 rhs=np.zeros(N)
 for e,i in enumerate(idx):np.add.at(rhs,i,h*(phi.T*w)@source(c,h*(e+t)))
 exact_nodes=exact(c,x)[0];ref=exact_nodes.copy()
 f=np.arange(1,N-1);pins=np.array([0,N-1])
 if len(f):ref[f]=spsolve(A[f][:,f],rhs[f]-A[f][:,pins]@ref[pins])
 err=float(max(abs(u-ref)));assert err<1e-7,(key,err)
 rr=float(np.linalg.norm((A@u-rhs)[f]))
 # Independently evaluate interpolation and its derivative at 12-point quadrature.
 t,w=quad(12);phi,dp=basis(p,t)
 l2=0.;h1=0.
 for e,i in enumerate(idx):
  val,grad=exact(c,h*(e+t));l2+=h*np.dot(w,(phi@u[i]-val)**2);h1+=h*np.dot(w,(dp@u[i]/h-grad)**2)
 cond=1.
 if len(f):
  M=A[f][:,f].toarray()
  if mode==2:
   # Compute numerical Schur complement independently (odd midpoint DOFs).
   v=np.where(f%2==0)[0];m=np.where(f%2==1)[0]
   M=M[np.ix_(v,v)]-M[np.ix_(v,m)]@np.linalg.solve(M[np.ix_(m,m)],M[np.ix_(m,v)]) if len(v) else np.zeros((0,0))
  if len(M):
   eig=eigvalsh(M);cond=eig[-1]/eig[0]
 out.append(dict(id=key,case=c,elements=n,method=mode,dofs=N,solved_dofs=row["solved_dofs"],max_sparse_error=err,free_residual=rr,L2=np.sqrt(l2),H1=np.sqrt(h1),max_nodal_error=max(abs(u-exact_nodes)),condition=cond))
if any(z["method"]==2 for z in out):
 for c in range(3):
  for n in [1,4,8,16,32,64]:
   a=[z for z in out if z["case"]==c and z["elements"]==n]
   assert len(a)==3
   assert abs(a[1]["L2"]-a[2]["L2"])<1e-7 and abs(a[1]["H1"]-a[2]["H1"])<1e-7
   if c==0:assert a[2]["L2"]<1e-8 and a[2]["H1"]<1e-7
   if n>=4 and c!=0:assert a[2]["L2"]<a[0]["L2"] and a[2]["H1"]<a[0]["H1"]
with (d/"oracle.csv").open("w") as f:
 w=csv.DictWriter(f,fieldnames=list(out[0]));w.writeheader();w.writerows(out)
print("Independent SciPy sparse reference",len(out),"configs; max field difference",max(r["max_sparse_error"] for r in out))
