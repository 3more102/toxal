import csv,sys,os,collections
for k in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS"):os.environ[k]="1"
from pathlib import Path
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve
p=Path(sys.argv[1]);out=Path(sys.argv[2]);out.mkdir(exist_ok=True,parents=True)
def tab(n):return list(csv.DictReader(open(p/n)))
def group(rows,*keys):
 d=collections.defaultdict(list)
 for r in rows:d[tuple(int(r[k])for k in keys)].append(r)
 return d
perms=group(tab('permutation.csv'),'side','shuffled');samples=group(tab('samples.csv'),'case');cgfields=group(tab('cg_fields.csv'),'case')
def permutation(side,shuffle):
 p=list(range(side*side));x=0x4972a8534e0b19c7;mask=(1<<64)-1
 if shuffle:
  for i in range(len(p),1,-1):
   x^=(x<<13)&mask;x^=x>>7;x^=(x<<17)&mask;j=x%i;p[i-1],p[j]=p[j],p[i-1]
 return np.array(p)
def matrix(side,shuffle):
 n=side*side;p=permutation(side,shuffle);rr=[];cc=[];vv=[]
 for i in range(n):
  yy,xx=divmod(i,side);d=.25
  for j in ([i-1]if xx else [])+([i+1]if xx+1<side else [])+([i-side]if yy else [])+([i+side]if yy+1<side else []):
   w=1+(i+j)%7/8;rr.append(p[i]);cc.append(p[j]);vv.append(-w);d+=w
  rr.append(p[i]);cc.append(p[i]);vv.append(d)
 return coo_matrix((vv,(rr,cc)),shape=(n,n)).tocsr(),p
def inp(n,q):return ((np.arange(n,dtype=np.int64)*73+q*41)%251-125).astype(float)/64
def digest(y):
 h=14695981039346656037
 for v in y.astype('<f8',copy=False).view('<u8'):h=((h^int(v))*1099511628211)&((1<<64)-1)
 return h
def topology(A,parts):
 n=A.shape[0];b=np.array([i*(n//parts)+min(i,n%parts)for i in range(parts+1)]);owner=np.searchsorted(b,np.arange(n),side='right')-1
 ghost=0;peers=set();mxg=0;mxn=0
 for k in range(parts):
  sub=A[b[k]:b[k+1]]
  unique=np.unique(sub.indices);foreign=unique[owner[unique]!=k];ghost+=len(foreign);mxg=max(mxg,len(foreign));mxn=max(mxn,sub.nnz)
  peers.update((int(x),k)for x in owner[foreign])
 indices=A.nnz+n+parts+n+ghost+n+3*ghost
 return ghost,len(peers),max(np.diff(b)),mxn,mxg,8*indices+8*(A.nnz+n+ghost)
cache={};memo={};results=[];count=0
for r in tab('summary.csv'):
 case,side,shuffle,parts,q=(int(r[k])for k in ('case','side','shuffled','partitions','input'))
 key=(side,shuffle)
 if key not in cache:
  A,p0=matrix(*key);assert np.array_equal(p0,np.array([int(a['row'])for a in perms[key]]));cache[key]=A
 A=cache[key];n=A.shape[0]
 g,peers,mr,mn,mg,payload=topology(A,parts)
 assert (g,peers,mr,mn,mg,payload,8*g,A.nnz)==tuple(int(r[k])for k in ('ghost','peers','max_rows','max_nnz','max_ghost','payload','ghost_bytes','nnz'))
 k0=(*key,q)
 if k0 not in memo:
  x=inp(n,q);y=A@x;memo[k0]=(y,digest(y),float(np.dot(x,y)),float(np.linalg.norm(y)))
 y,h,d,norm=memo[k0]
 assert h==int(r['vector_digest']),(case,h,r['vector_digest'])
 assert d==float(r['dot']) and abs(norm-float(r['norm']))<=1e-12*max(1,norm)
 for a in samples[(case,)]:assert y[int(a['row'])]==float(a['value'])
 count+=n;results.append(dict(case=case,side=side,shuffled=shuffle,partitions=parts,workers=int(r['workers']),input=q,ghost=g,peers=peers,payload=payload,full_vector_digest=h,dot=d,norm=norm))
cgref=[];byshuffle={}
for r in tab('cg.csv'):
 case,side,shuffle=(int(r[k])for k in ('case','side','shuffled'));A=cache[(side,shuffle)]
 x=inp(A.shape[0],7);rhs=A@x;ref=spsolve(A,rhs);v=np.array([float(a['solution'])for a in cgfields[(case,)]])
 err=np.max(abs(ref-v));res=np.linalg.norm(A@v-rhs)
 assert err<2e-9 and res<1e-8
 if shuffle in byshuffle:
  assert np.array_equal(v,byshuffle[shuffle][0]) and int(r['iterations'])==byshuffle[shuffle][1]
 else:byshuffle[shuffle]=(v,int(r['iterations']))
 cgref.append([case,shuffle,int(r['iterations']),err,res])
with open(out/'reference.csv','w')as f:
 w=csv.DictWriter(f,fieldnames=results[0].keys());w.writeheader();w.writerows(results)
with open(out/'cg_reference.csv','w')as f:
 w=csv.writer(f);w.writerow(['case','shuffled','iterations','independent_sparse_error_max','independent_residual']);w.writerows(cgref)
print('products',len(results),'complete row digests over',count,'rows','CG controls',cgref)
for side in [16,32,64,128]:
 for parts in [4,16]:
  a=next(r for r in results if r['side']==side and r['partitions']==parts and r['shuffled']==0)
  b=next(r for r in results if r['side']==side and r['partitions']==parts and r['shuffled']==1)
  print('side',side,'parts',parts,'natural/shuffled ghost',a['ghost'],b['ghost'],'ratio',b['ghost']/a['ghost'],'payload',a['payload'],b['payload'])
# Optional separate scaling files: full independent topology and dyadic dot/norm.
for filename in sys.argv[3:]:
 r=next(csv.DictReader(open(filename)));side,parts,shuffle=[int(r[k])for k in ('side','partitions','shuffled')];A,_=matrix(side,shuffle);g,peers,mr,mn,mg,payload=topology(A,parts);x=inp(A.shape[0],3);y=A@x
 assert (g,peers,payload,8*g,A.nnz)==tuple(int(r[k])for k in ('ghost','peers','payload','ghost_bytes','nnz'));assert float(r['dot'])==np.dot(x,y);assert abs(float(r['norm'])-np.linalg.norm(y))<1e-10
 print('scaling',side,parts,shuffle,'ghost',g,'payload',payload,'apply',r['apply_mean_seconds'])
