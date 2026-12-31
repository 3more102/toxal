"""Independent SciPy stencil, exact-Fraction IEEE rows, and partition oracle.
Raw binary is little-endian IEEE754 double, no native helper called."""
import csv,pathlib,sys,hashlib,bisect,collections,math
from fractions import Fraction
import numpy as np
from scipy.sparse import diags,eye,kron
d=pathlib.Path(sys.argv[1])
def read(name):return list(csv.DictReader(open(d/name)))
cases=read("cases.csv");summ=collections.defaultdict(list);parts=collections.defaultdict(list)
for r in read("summary.csv"):summ[r["id"]].append(r)
for r in read("partitions.csv"):parts[(r["id"],int(r["requested"]))].append(r)
out=[]
for row in cases:
 id=row["id"];fam=row["family"];n=int(row["n"]);N=int(row["rows"])
 x=np.fromfile(d/(id+"_input.bin"),dtype='<f8');raw=(d/(id+"_output.bin")).read_bytes()
 y=np.frombuffer(raw,dtype='<f8');assert len(y)==N
 if fam.startswith("grid"):
  T=diags([-np.ones(n-1),2*np.ones(n),-np.ones(n-1)],[-1,0,1],format='csr');I=eye(n,format='csr')
  A=(kron(kron(I,I),T)+kron(kron(I,T),I)+kron(kron(T,I),I)).tocsr()
  ref=A@x
  err=float(np.max(np.abs(ref-y)))
  weights=np.diff(A.indptr).astype(np.int64)+1
  if fam=="grid_poly":
   assert np.array_equal(y,ref);analytic=0.
  else:
   analytic=float(np.max(abs(y-(6-6*math.cos(math.pi/(n+1)))*x)))
   assert err<2e-13 and analytic<2e-13,(id,err,analytic)
 elif fam=="skew":
  weights=np.ones(N,dtype=np.int64)*2;weights[:128]=1025
  ref=np.full(N,x[0]);ref[:128]=sum(int(z) for z in x);assert np.array_equal(ref,y)
  err=analytic=0.
 else:
  pattern=[(3,[(np.finfo(float).max,2.),(-np.finfo(float).max,2.),(1.,1.)]),(3,[(1e16,1.),(1.,1.),(-1e16,1.)]),(1,[(np.nextafter(0.,1.),1.5)]),(2,None),(0,[]),(2,[(3.,1.),(5.,1.)])]
  weights=np.array([pattern[i%6][0]+1 for i in range(N)])
  for i,z in enumerate(y):
   terms=pattern[i%6][1]
   if terms is None:assert np.isnan(z)
   else:
    q=sum((Fraction(float(a))*Fraction(float(b)) for a,b in terms),Fraction(0))
    assert z==float(q),(i,z,float(q))
  err=analytic=0.
 assert int(weights.sum())==N+int(row["nnz"])
 prefix=[0]+list(np.cumsum(weights,dtype=np.int64))
 # FNV64 over native binary bytes, independent implementation.
 h=14695981039346656037
 for b in raw:h=((h^b)*1099511628211)&0xffffffffffffffff
 max_imbalance=0.;used_max=0
 for r in summ[id]:
  workers=int(r["used"]);requested=int(r["requested"]);used_max=max(used_max,workers)
  assert int(r["hash"])==h and int(r["bit_equal"])==1
  expected=1 if requested==0 else min(requested,N,max(1,prefix[-1]//4096))
  assert workers==expected
  boundaries=[0]
  for p in range(1,workers):
   target=prefix[-1]//workers*p+min(p,prefix[-1]%workers)
   lower=boundaries[-1]+1;upper=N-(workers-p)
   boundaries.append(min(upper,max(lower,bisect.bisect_left(prefix,target))))
  boundaries.append(N)
  ss=parts[(id,requested)];assert len(ss)==workers
  actual=[int(ss[0]["first"])]+[int(z["end"]) for z in ss]
  assert actual==boundaries
  loads=[prefix[b]-prefix[a] for a,b in zip(boundaries,boundaries[1:])]
  assert loads==[int(z["weighted_work"]) for z in ss]
  max_imbalance=max(max_imbalance,max(loads)/(sum(loads)/len(loads)))
 out.append(dict(id=id,rows=N,nnz=row['nnz'],max_scipy_error=err,max_analytic_error=analytic,workers_max=used_max,partition_peak_over_mean=max_imbalance,sha256=hashlib.sha256(raw).hexdigest()))
with (d/"oracle.csv").open("w") as f:
 w=csv.DictWriter(f,fieldnames=list(out[0]));w.writeheader();w.writerows(out)
print("Independent stencil/Fraction/partition",len(out),"cases",sum(z['rows'] for z in out),"rows, max SciPy error",max(z['max_scipy_error'] for z in out))
