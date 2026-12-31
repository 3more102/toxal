import csv,sys,collections,os
for k in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):os.environ[k]='1'
from pathlib import Path
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve
p=Path(sys.argv[1]);out=Path(sys.argv[2]);out.mkdir(exist_ok=True,parents=True)
def tab(n):return list(csv.DictReader(open(p/n)))
def group(n,key):
 d=collections.defaultdict(list)
 for r in tab(n):d[int(r[key])].append(r)
 return d
nodes=group('nodes.csv','mesh');cells=group('cells.csv','mesh');fields=group('fields.csv','case');coefs=group('coefficients.csv','case')
records=[];maxnative=0.;maxdual=0.;maxr=0.
for a in tab('summary.csv'):
 c,m,var,wkind,dtype=(int(a[k])for k in ('case','mesh','variant','weight','dual'))
 ns=nodes[m];cs=cells[m];P=np.array([[float(r[k])for k in ('x','y','z')]for r in ns]);C=np.array([[int(r[k])for k in ('a','b','c','d')]for r in cs])
 ef=np.array([int(r['ef'])for r in ns],bool);tf=np.array([int(r['tf'])for r in ns],bool);lift=np.array([float(r['lift'])for r in ns])
 M=np.transpose(P[C[:,1:]]-P[C[:,0,None]],(0,2,1));inv=np.linalg.inv(M);vol=abs(np.linalg.det(M))/6;G=np.concatenate((-inv.sum(axis=1)[:,None,:],inv),axis=1)
 K=vol[:,None,None]*np.einsum('eid,ejd->eij',G,G);row=np.repeat(C,4,axis=1).ravel();col=np.tile(C,(1,4)).ravel()
 def mat(k):return coo_matrix(((K*k[:,None,None]).ravel(),(row,col)),shape=(len(P),len(P))).tocsr()
 def load(q):
  f=np.zeros(len(P));np.add.at(f,C.ravel(),np.repeat(vol*q/4,4));return f
 sigma,k,base=(np.array([float(r[name])for r in coefs[c]])for name in ('sigma','k','base'));A=mat(sigma);B=mat(k);q0=load(base)
 def joule(v):
  grad=np.einsum('ei,eid->ed',v[C],G);density=sigma*np.sum(grad**2,axis=1);return density,load(density)
 q=fields[c]
 vr,tr,vn,tn,w,z,y=(np.array([float(r[k])for r in q])for k in ('V_trial','T_trial','V_full','T_full','w','zdual','ydual'))
 Ae=A[~ef][:,~ef];Bt=B[~tf][:,~tf]
 V=vr.copy();V[~ef]=spsolve(Ae,-A[~ef][:,ef]@V[ef]);_,fj=joule(V)
 T=np.zeros(len(P));T[~tf]=spsolve(Bt,(q0+fj)[~tf])
 maxnative=max(maxnative,np.max(abs(vn-V)),np.max(abs(tn-T)))
 # Reconstruct derivative of weighted integrated Joule power independently.
 avg=z[C].mean(axis=1);gv=np.einsum('ei,eid->ed',vr[C],G)
 local=2*avg[:,None]*sigma[:,None]*vol[:,None]*np.einsum('ed,eid->ei',gv,G)
 ell=np.zeros(len(P));np.add.at(ell,C.ravel(),local.ravel())
 rz=(B@z-w)[~tf];ry=(A@y-ell)[~ef]
 for rr,bound in [(np.linalg.norm(rz),float(a['rZ'])),(np.linalg.norm(ry),float(a['rY']))]:
  assert rr<=bound+2e-12,(c,rr,bound)
  maxr=max(maxr,rr-bound)
 if dtype==0:
  zs=spsolve(Bt,w[~tf]);ys=spsolve(Ae,ell[~ef])
  maxdual=max(maxdual,np.max(abs(zs-z[~tf])),np.max(abs(ys-y[~ef])))
 J=float(w@T);trial=float(w@tr)
 for prefix in ('naive','one','two',''):
  lo=float(a[(prefix+'_' if prefix else '')+'lo']);hi=float(a[(prefix+'_' if prefix else '')+'hi'])
  assert lo-1e-10<=J<=hi+1e-10,(c,prefix,J,lo,hi)
 assert float(a['trial_lo'])-1e-12<=trial<=float(a['trial_hi'])+1e-12
 lo,hi,mid,rad=(float(a[k])for k in ('lo','hi','corrected','radius'))
 assert lo<=mid<=hi and abs(J-mid)<=rad+1e-10
 assert int(a['status'])==(0 if rad<=float(a['tolerance']) else 1)
 widths=[float(a[k+'hi'])-float(a[k+'lo']) for k in ('naive_','one_','two_','')]
 assert widths[3]<=min(widths[:3])+1e-12
 records.append([c,m,var,wkind,dtype,int(a['status']),J,trial,mid,rad,*widths,abs(mid-J),np.linalg.norm(rz),np.linalg.norm(ry)])
assert len(records)==56 and maxnative<1e-8 and maxdual<1e-7,(len(records),maxnative,maxdual)
with open(out/'reference.csv','w')as f:
 w=csv.writer(f);w.writerow(['case','mesh','variant','weight','dual','status','reference','trial','corrected','radius','naive_width','thermal_dual_width','coupled_dual_width','intersection_width','corrected_error','actual_rZ','actual_rY']);w.writerows(records)
print('cases',len(records),'independent sparse primal solves',2*len(records),'independent sparse dual solves',2*sum(r[4]==0 for r in records),'native primal max error',maxnative,'native dual max error',maxdual,'status',collections.Counter(r[5]for r in records))
