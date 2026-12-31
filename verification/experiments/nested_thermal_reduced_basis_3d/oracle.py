import csv,sys,collections,os
for k in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):os.environ[k]='1'
from pathlib import Path
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve
p=Path(sys.argv[1]);out=Path(sys.argv[2]);out.mkdir(exist_ok=True,parents=True)
def tab(n):return list(csv.DictReader(open(p/n)))
def group(n,*keys):
 d=collections.defaultdict(list)
 for r in tab(n):d[tuple(int(r[k])for k in keys)].append(r)
 return d
nodes=group('nodes.csv','case','level');cells=group('cells.csv','case','level');mids=group('midpoints.csv','case')
params=group('parameters.csv','case','type');rounds=group('rounds.csv','case','round');fields=group('fields.csv','case','heldout','route')
def data(cid,lev):
 n=nodes[cid,lev];c=cells[cid,lev]
 P=np.array([[float(a[k]) for k in ('x','y','z')]for a in n]);C=np.array([[int(a[k]) for k in ('a','b','c','d')]for a in c])
 fixed=np.array([int(a['fixed']) for a in n],bool)
 modes=np.array([[float(a[k]) for k in ('k0','k1','f0','f1')]for a in c])
 M=np.transpose(P[C[:,1:]]-P[C[:,0,None]],(0,2,1));inv=np.linalg.inv(M);vol=abs(np.linalg.det(M))/6
 G=np.concatenate((-inv.sum(axis=1)[:,None,:],inv),axis=1)
 cell=vol[:,None,None]*np.einsum('eid,ejd->eij',G,G);row=np.repeat(C,4,axis=1).ravel();col=np.tile(C,(1,4)).ravel()
 A=[coo_matrix(((cell*modes[:,k,None,None]).ravel(),(row,col)),shape=(len(P),len(P))).tocsr() for k in range(2)]
 f=[]
 for k in (2,3):
  q=np.zeros(len(P));np.add.at(q,C.ravel(),np.repeat(vol*modes[:,k]/4,4));f.append(q)
 assert np.array_equal(fixed,(P[:,0]==0)|(P[:,0]==1))
 return P,C,fixed,modes,vol,A,f,inv
def system(d,par):
 a=d[5][0]*par[0]+d[5][1]*par[1];q=d[6][0]*par[2]+d[6][1]*par[3];return a,q
native_full_ref=0;reference_solves=0;greedy_pred_count=0;maxres=0.;maxnative=0.;max_pred=0.;max_vol=max_mid=max_bary=0.;results=[];tracking=[]
def full(d,par):
 global reference_solves
 a,f=system(d,par);free=~d[2];v=np.zeros(len(f));v[free]=spsolve(a[free][:,free],f[free]);reference_solves+=1;return v
def append(Q,v):
 original=np.linalg.norm(v);w=v.copy()
 for _ in range(2):
  for q in Q:w-=np.dot(w,q)*q
 n=np.linalg.norm(w)
 if original and n>1e-10*original:Q.append(w/n);return True
 return False
def reduced(d,par,Q):
 a,f=system(d,par);q=np.column_stack(Q);v=q@np.linalg.solve(q.T@(a@q),q.T@f)
 r=np.linalg.norm((a@v-f)[~d[2]]);limit=max(1e-13,.01*np.linalg.norm(f[~d[2]]))
 return v,r,limit
for s in tab('summary.csv'):
 cid=int(s['case']);c=data(cid,0);d=data(cid,1)
 P,C,fixed,modes,vol,A,F,inv=c;N,T,ff,mm,vv,AA,FF,inv2=d
 assert len(P)==int(s['coarse_nodes']) and len(C)==int(s['coarse_cells']) and len(N)==int(s['fine_nodes']) and len(T)==int(s['fine_cells'])
 parent=np.array([int(a['parent'])for a in cells[cid,1]])
 assert np.array_equal(mm,modes[parent])
 assert np.array_equal(N[:len(P)],P)
 mv=mids[cid,];edge=np.array([[int(a['left']),int(a['right'])]for a in mv]);assert np.array_equal(np.array([int(a['node'])for a in mv]),np.arange(len(P),len(N)))
 miderr=np.max(abs(N[len(P):]-(P[edge[:,0]]+P[edge[:,1]])*.5));max_mid=max(max_mid,miderr);assert miderr<2e-15
 cv=np.bincount(parent,weights=vv,minlength=len(C));ve=np.max(abs(cv/vol-1));max_vol=max(max_vol,ve);assert ve<1e-12
 q=np.einsum('eij,evj->evi',inv[parent],N[T]-P[C[parent,0,None]])
 bary=np.concatenate((1-q.sum(axis=-1,keepdims=True),q),axis=-1)
 be=max(0.,-float(bary.min()),float(bary.max())-1);assert be<1e-12;max_bary=max(max_bary,be)
 pars=[np.array([[float(r[k])for k in ('k0','k1','f0','f1')]for r in params[cid,i]])for i in range(3)]
 Qc=[]
 for par in pars[0]:append(Qc,full(c,par))
 Q=[]
 for a in Qc:append(Q,np.r_[a,(a[edge[:,0]]+a[edge[:,1]])*.5])
 assert len(Q)==int(s['seed_rank']);initial=[q.copy()for q in Q];attempted=set();rt=sorted(j for k,j in rounds if k==cid)
 for it in rt:
  r=rounds[cid,it];assert len(r)==len(pars[1]) and int(r[0]['rank_before'])==len(Q)
  residuals=[];limits=[]
  for j,par in enumerate(pars[1]):
   _,res,lim=reduced(d,par,Q);greedy_pred_count+=1
   residuals.append(res);limits.append(lim)
   maxres=max(maxres,abs(res-float(r[j]['residual'])))
   assert abs(res-float(r[j]['residual']))<1e-10 and abs(lim-float(r[j]['limit']))<1e-13,(cid,it,j,res,r[j]['residual'])
  j=int(r[0]['selected'])
  if j>=0:
   allowed=[i for i in range(len(residuals)) if i not in attempted and residuals[i]>limits[i]]
   expected=max(allowed,key=lambda i:residuals[i]/limits[i]);assert j==expected,(cid,it,j,expected)
   attempted.add(j);added=append(Q,full(d,pars[1][j]));assert int(r[0]['appended'])==added
  assert len(Q)==int(r[0]['rank_after'])
  tracking.append([cid,it,len(Q),j,max(np.array(residuals)/limits)])
 assert len(Q)==int(s['rank']) and len(attempted)==int(s['fine_solves'])
 # Finite candidate termination is a separately tested decision.
 assert int(s['stop'])==0 and max(np.array(residuals)/limits)<=1
 assert int(rounds[cid,rt[-1]][0]['selected'])==-1
 direct=[]
 for par in pars[1]:append(direct,full(d,par))
 assert len(direct)==int(s['direct_rank'])
 for i,par in enumerate(pars[2]):
  exact=full(d,par)
  for route,basis in enumerate([initial,Q,direct]):
   r=fields[cid,i,route];native=np.array([float(a['predicted'])for a in r]);fullnative=np.array([float(a['full'])for a in r])
   pred,res,lim=reduced(d,par,basis);native_full_ref+=1
   maxnative=max(maxnative,np.max(abs(exact-fullnative)));max_pred=max(max_pred,np.max(abs(pred-native)))
   assert np.max(abs(pred-native))<1e-8 and abs(res-float(r[0]['residual']))<1e-9
   assert int(r[0]['status'])==(0 if res<=lim else 2)
   err=np.linalg.norm(native-exact)/np.linalg.norm(exact)
   results.append([cid,i,route,len(basis),res,lim,int(r[0]['status']),err,np.max(abs(native-exact))])
assert maxnative<1e-8 and len(results)==36
with open(out/'heldout.csv','w')as f:
 w=csv.writer(f);w.writerow(['case','heldout','route','rank','independent_residual','limit','native_status','relative_l2_error','max_abs_error']);w.writerows(results)
with open(out/'round-audit.csv','w')as f:
 w=csv.writer(f);w.writerow(['case','round','rank','selected','max_residual_ratio']);w.writerows(tracking)
print('fixtures',len(tab('summary.csv')),'independent sparse full solves',reference_solves,'greedy predictions',greedy_pred_count,'heldout route checks',native_full_ref,'native full max diff',maxnative,'native ROM max diff',max_pred,'greedy residual max abs diff',maxres,'midpoint',max_mid,'parent volume',max_vol,'barycentric',max_bary)
