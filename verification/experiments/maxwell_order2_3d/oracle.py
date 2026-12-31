import csv,itertools,sys
from pathlib import Path
from collections import defaultdict
import numpy as np
from scipy.linalg import eigh
from scipy.sparse import coo_matrix
from numpy.polynomial.legendre import leggauss
p=Path(sys.argv[1]);out=Path(sys.argv[2]);out.mkdir(exist_ok=True,parents=True)
def read(name):return list(csv.DictReader(open(p/name)))
def groups(name):
 result=defaultdict(list)
 for r in read(name):result[int(r['case'])].append(r)
 return result
u,w=leggauss(5);u=(u+1)/2;w=w/2
# Duffy product quadrature of order five, independent of native exact moments.
bary=[];weights=[]
for i,j,k in itertools.product(range(5),repeat=3):
 r=u[i];s=(1-r)*u[j];t=(1-r)*(1-u[j])*u[k]
 bary.append([1-r-s-t,r,s,t]);weights.append(w[i]*w[j]*w[k]*(1-r)**2*(1-u[j]))
bary=np.array(bary);weights=np.array(weights)
assert abs(weights.sum()-1/6)<1e-15
def basis(ids,P,l):
 G=np.linalg.inv(np.vstack([np.ones(4),P.T]))[:,1:]
 S=sorted(range(4),key=lambda i:ids[i]);key=[];abc=[]
 for i,j in itertools.combinations(S,2):
  for n in range(2):key.append((0,ids[i],ids[j],ids[j],n));abc.append((i if n==0 else j,i,j))
 for i,j,k in itertools.combinations(S,3):
  key.extend([(1,ids[i],ids[j],ids[k],0),(1,ids[i],ids[j],ids[k],1)])
  abc.extend([(i,j,k),(j,k,i)])
 val=np.empty((len(l),20,3));curl=np.empty_like(val)
 for e,(a,b,c) in enumerate(abc):
  val[:,e]=l[:,a,None]*(l[:,b,None]*G[c]-l[:,c,None]*G[b])
  # Direct Cartesian Jacobian derivative of the two quadratic monomials.
  grad_ab=l[:,a,None]*G[b]+l[:,b,None]*G[a]
  grad_ac=l[:,a,None]*G[c]+l[:,c,None]*G[a]
  D=G[c][None,:,None]*grad_ab[:,None,:]-G[b][None,:,None]*grad_ac[:,None,:]
  curl[:,e]=np.column_stack((D[:,2,1]-D[:,1,2],D[:,0,2]-D[:,2,0],D[:,1,0]-D[:,0,1]))
 return key,val,curl,G
def matrices(ids,P):
 key,V,C,G=basis(ids,P,bary)
 det=abs(np.linalg.det(np.vstack([np.ones(4),P.T])))
 m=np.einsum('q,qik,qjk->ij',weights*det,V,V)
 k=np.einsum('q,qik,qjk->ij',weights*det,C,C)
 return key,m,k
def rel(a,b):
 return float(np.max(abs(a-b))/max(np.max(abs(b)),np.finfo(float).tiny))
local=groups("local.csv");geom=groups("geometry.csv");evaluation=groups("evaluation.csv")
rng=np.random.default_rng(581)
l=rng.dirichlet(np.ones(4),size=45)
stats=[];orient={}
with open(out/'local_reference.csv','w') as f:
 wr=csv.writer(f);wr.writerow(['case','mass_relative','curl_relative','value_relative','curl_sample_relative','linear_reproduction_relative','P2_grad_reproduction_relative','P2_grad_curl_relative','local_curl_nullity','mass_rank','orientation_relative'])
 for i,g in geom.items():
  P=np.array([[float(r[k]) for k in ('x','y','z')] for r in g]);ids=[int(r['node']) for r in g]
  keys,m,k=matrices(ids,P)
  rows=local[i];nm=np.array([float(r['mass']) for r in rows]).reshape(20,20);nk=np.array([float(r['curl']) for r in rows]).reshape(20,20)
  es=evaluation[i];b=np.array([[1-float(r['r'])-float(r['s'])-float(r['t']),float(r['r']),float(r['s']),float(r['t'])] for r in es[::20]])
  _,v,c,_=basis(ids,P,b)
  nv=np.array([[float(r[j]) for j in ('vx','vy','vz')]for r in es]).reshape(10,20,3)
  nc=np.array([[float(r[j]) for j in ('cx','cy','cz')]for r in es]).reshape(10,20,3)
  _,v1,c1,G=basis(ids,P,l)
  A=v1.transpose(0,2,1).reshape(-1,20);C=c1.transpose(0,2,1).reshape(-1,20)
  target=np.zeros((len(l),3,12));col=0
  # All vector-valued linear polynomials (4 barycentric x 3 components).
  for j,d in itertools.product(range(4),range(3)):target[:,d,col]=l[:,j];col+=1
  target=target.reshape(-1,12);coef=np.linalg.lstsq(A,target,rcond=None)[0]
  lin=rel(A@coef,target)
  # All ten scalar quadratic nodal monomials, including the constant
  # dependency; the exact gradient field should have zero curl.
  grad=np.empty((len(l),3,10));col=0
  for a,b in itertools.combinations_with_replacement(range(4),2):
   grad[:,:,col]=l[:,a,None]*G[b]+l[:,b,None]*G[a];col+=1
  target=grad.reshape(-1,10);coeff=np.linalg.lstsq(A,target,rcond=None)[0]
  graderror=rel(A@coeff,target);curlerror=np.max(abs(C@coeff))/max(np.max(abs(C)),1e-300)
  e=np.linalg.eigvalsh(k);null=int(np.sum(abs(e)<1e-10*max(abs(e))))
  rank=int(np.linalg.matrix_rank(m))
  block=(i-1)//24;orient.setdefault(block,(nm,nk))
  o=max(rel(nm,orient[block][0]),rel(nk,orient[block][1]))
  row=[rel(nm,m),rel(nk,k),rel(nv,v),rel(nc,c),lin,graderror,curlerror,null,rank,o]
  assert max(row[:7])<2e-11 and null==9 and rank==20 and o<2e-12,(i,row)
  wr.writerow([i,*row]);stats.append(row)
 print('local cases',len(stats),'max errors',np.max(stats,axis=0),flush=True)
summary=read('summary.csv');g=groups('nodes.csv');cs=groups('cells.csv');d=groups('dofs.csv');mats=groups('matrices.csv');eig=groups('eigen.csv')
with open(out/'cavity_reference.csv','w') as f:
 wr=csv.writer(f);wr.writerow(['case','free','nullity','expected_nullity','mass_relative','curl_relative','native_order2_eigen_relative','native_order2_first_lambda','independent_order2_first_lambda','analytic_lambda','order1_frequency_error','order2_frequency_error','independent_only'])
 for s in summary:
  i=int(s['case']);N=int(s['N2']);P=np.array([[float(r[k]) for k in ('x','y','z')]for r in g[i]])
  con=np.array([[int(r[k]) for k in ('a','b','c','d')]for r in cs[i]])
  # Independently construct boundary faces by multiplicity.
  from collections import Counter
  fc=Counter(tuple(sorted(c[a] for a in f)) for c in con for f in itertools.combinations(range(4),3))
  bc=[f for f,n in fc.items()if n==1];be={tuple(x)for f in bc for x in itertools.combinations(f,2)}
  all_edges={tuple(sorted(x))for c in con for x in itertools.combinations(c,2)}
  interior=set(range(len(P)))-set(x for f in bc for x in f)
  expected_null=len(interior)+len(all_edges-be) # quadratic scalar H1 interior DOFs
  expected_keys=[]
  for a,b in sorted(all_edges-be):
   for mode in range(2):expected_keys.append((0,a,b,b,mode))
  for a,b,c in sorted(f for f,n in fc.items() if n==2):
   for mode in range(2):expected_keys.append((1,a,b,c,mode))
  kd=[tuple(int(r[k])for k in ('entity','a','b','c','mode'))for r in d[i]]
  assert kd==expected_keys and len(kd)==N
  idx={key:j for j,key in enumerate(kd)}
  row=[];col=[];mi=[];ki=[]
  for c in con:
   key,m,k=matrices(list(c),P[c])
   active=[j for j,x in enumerate(key)if x in idx]
   for a,b in itertools.product(active,repeat=2):
    row.append(idx[key[a]]);col.append(idx[key[b]]);mi.append(m[a,b]*float(s['eps']));ki.append(k[a,b]/float(s['mu']))
  M=coo_matrix((mi,(row,col)),shape=(N,N)).toarray();K=coo_matrix((ki,(row,col)),shape=(N,N)).toarray()
  nM=np.zeros_like(M);nK=np.zeros_like(K)
  for r in mats[i]:
   a,b=int(r['i']),int(r['j']);nM[a,b]=float(r['M']);nK[a,b]=float(r['K'])
  mr,kr=rel(nM,M),rel(nK,K);assert mr<1e-12 and kr<1e-12,(i,mr,kr)
  w=eigh(K,M,eigvals_only=True);null=int(np.count_nonzero(abs(w)<=1e-10*max(abs(w))))
  assert null==expected_null
  e=w[null:null+6];native=np.array([float(r['lambda'])for r in eig[i]if r['order']=='2'])
  ne=rel(native,e[:len(native)])if len(native)else 0.
  if len(native):assert ne<1e-10 and int(s['null2'])==null
  lengths=sorted([float(s[k]) for k in ('Lx','Ly','Lz')],reverse=True)
  exact=np.pi**2*(1/lengths[0]**2+1/lengths[1]**2)/(float(s['eps'])*float(s['mu']))
  l1=float(next(r['lambda']for r in eig[i]if r['order']=='1'))
  er1=abs(np.sqrt(l1/exact)-1);er2=abs(np.sqrt(e[0]/exact)-1)
  wr.writerow([i,N,null,expected_null,mr,kr,ne,native[0]if len(native) else '',e[0],exact,er1,er2,int(not len(native))]);f.flush()
  print('case',i,'free',N,'null',null,'matrix',mr,kr,'eigen relative',ne,'first error',er1,er2,'independent only',not len(native),flush=True)
