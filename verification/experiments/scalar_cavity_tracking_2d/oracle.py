import csv,pathlib,sys,collections,itertools
import numpy as np
from scipy.linalg import eigh,cholesky,svdvals
from scipy.optimize import linear_sum_assignment
p=pathlib.Path(sys.argv[1])
def read(name,*keys):
 d=collections.defaultdict(list)
 for r in csv.DictReader(open(p/name)):d[tuple(int(r[k]) for k in keys)].append(r)
 return d
def v(r,k):return float(r[k])
def arr(rows,k):return np.array([v(r,k) for r in rows])
nd=read('nodes.csv','n');ce=read('cells.csv','n','snapshot');fi=read('fields.csv','n','snapshot','mode');ev=read('eigen.csv','n','snapshot')
su=read('summary.csv','n','pair');gr=read('groups.csv','n','pair','side','group');au=read('audits.csv','n','pair','side');ca=read('candidates.csv','n','pair');ma=read('matches.csv','n','pair');pr=read('provisional.csv','n','pair')
eigrows=[];audrows=[];pairrows=[];scorerows=[];marginrows=[];provisionalrows=[]
for (n,),nodes in nd.items():
 X=np.column_stack([arr(nodes,'x'),arr(nodes,'y')]);X=X/max(np.ptp(X,axis=0))
 es=np.array([[int(r[k]) for k in ('a','b','c')] for r in ce[n,0]])
 ec=collections.Counter(tuple(sorted(edge)) for t in es for edge in itertools.combinations(t,2))
 bd=set(i for edge,c in ec.items() if c==1 for i in edge)
 free=np.array([i for i in range(len(X)) if i not in bd]);N=len(free)
 local=[];K=np.zeros((len(X),len(X)));G=np.zeros_like(K)
 for e in es:
  t=X[e];a=abs(np.linalg.det(t[1:]-t[0]))/2;g=np.linalg.inv(np.c_[np.ones(3),t])[1:,:].T
  mass=a/12*(np.ones((3,3))+np.eye(3));local.append(mass)
  K[np.ix_(e,e)]+=a*g@g.T;G[np.ix_(e,e)]+=mass
 K=K[np.ix_(free,free)];G=G[np.ix_(free,free)];Ch=cholesky(G,lower=True)
 snaps={}
 for snap in range(9):
  M=np.zeros((len(X),len(X)))
  for e,a,r in zip(es,local,ce[n,snap]):M[np.ix_(e,e)]+=a*v(r,'eps')
  M=M[np.ix_(free,free)]
  ref=eigh(K,M,eigvals_only=True);modes=ev[n,snap];F=[];A=[];D=[]
  for r in modes:
   k=int(r['mode']);field=arr(fi[n,snap,k],'u');assert np.all(field[list(bd)]==0)
   x=field[free];x=x/max(abs(x));lam=v(r,'lambda')
   kx=K@x;mx=M@x;res=kx-lam*mx
   action=np.linalg.norm(res)/(np.linalg.norm(kx)+lam*np.linalg.norm(mx))
   dist=np.sqrt(2*np.sum(res*res/M.diagonal())/(x@mx))
   if snap!=8 and int(r["converged"]):
    assert abs(ref[k]-lam)<1e-8 and action<1e-7,(n,snap,k,ref[k],lam,action)
   eigrows.append([n,snap,k,lam,ref[k],abs(lam-ref[k]),action,dist])
   F.append(x);A.append(action);D.append(dist)
  snaps[snap]=(np.array(F).T,np.array(A),np.array(D),np.array([v(r,'lambda') for r in modes]))
 def groups(snap):
  F,A,D,l=snaps[snap];order=np.argsort(l,kind='stable');g=[]
  for i in order:
   if g and l[i]-l[g[-1][-1]]<=1e-7*max(l[i],l[g[-1][-1]])+D[i]+D[g[-1][-1]]:g[-1].append(i)
   else:g.append([i])
  return g
 for (nn,k),(r,) in su.items():
  if nn!=n:continue
  a=int(r['previous']);b=int(r['current']);F,A,D,l=snaps[a];J,B,E,m=snaps[b]
  for side,(Act,Dist) in enumerate([(A,D),(B,E)]):
   for z,c in enumerate(au[n,k,side]):
    assert abs(v(c,'action')-Act[z])<1e-12 and abs(v(c,'dist')-Dist[z])<1e-9
    audrows.append([n,k,side,z,Act[z],Dist[z],abs(v(c,'action')-Act[z]),abs(v(c,'dist')-Dist[z])])
  okay=all(A<=1e-7) and all(B<=1e-7)
  assert okay==bool(int(r['resolved']))
  if not okay:
   assert not ca[n,k] and not ma[n,k] and not pr[n,k];pairrows.append([n,k,0,0,0,0]);continue
  g=groups(a);h=groups(b)
  assert len(g)==int(r['prev_groups']) and len(h)==int(r['curr_groups'])
  for side,gs in [(0,g),(1,h)]:
   for i,group in enumerate(gs):assert set(group)==set(int(z['mode']) for z in gr[n,k,side,i])
  QA=[np.linalg.qr(Ch.T@F[:,group])[0] for group in g]
  QB=[np.linalg.qr(Ch.T@J[:,group])[0] for group in h]
  P=len(g);Q=len(h);W=np.zeros((P+Q,P+Q));W[:P,:Q]=-1e6
  cand={(int(z['previous']),int(z['current'])):z for z in ca[n,k]}
  for i,group in enumerate(g[:-1]):
   for j,group2 in enumerate(h[:-1]):
    if len(group)!=len(group2):continue
    score=svdvals(QA[i].T@QB[j])[-1]**2;z=cand.pop((i,j));eligible=score>=v(r,'min_overlap')
    assert abs(score-v(z,'score'))<1e-10 and eligible==bool(int(z['eligible']))
    if eligible:W[i,j]=score
    scorerows.append([n,k,i,j,score,int(eligible),abs(score-v(z,'score'))])
  assert not cand
  def assign(W):
   ii,jj=linear_sum_assignment(W,maximize=True)
   return W[ii,jj].sum(),list(zip(ii,jj))
  best,edges=assign(W);assert abs(best-v(r,'score'))<1e-10
  match={(int(z['previous']),int(z['current'])):z for z in ma[n,k]}
  provisional=pr[n,k]
  assert len({int(z['previous']) for z in provisional})==len(provisional)==len({int(z['current']) for z in provisional})
  assert abs(sum(v(z,'score') for z in provisional)-best)<1e-10
  for z in provisional:
   i,j=int(z['previous']),int(z['current']);WW=W.copy();WW[i,j]=-1e6;alt,_=assign(WW)
   margin=best-alt
   assert abs(W[i,j]-v(z,'score'))<1e-10 and abs(margin-v(z,'margin'))<1e-10
   assert ((i,j) in match)==(margin>v(r,'min_margin'))
   provisionalrows.append([n,k,i,j,W[i,j],margin,int((i,j) in match),abs(margin-v(z,'margin'))])
  npass=0;st0=[2]*P;st1=[2]*Q;st0[-1]=st1[-1]=3
  for i in range(P):
   if np.any(W[i,:Q]>0):st0[i]=1
  for j in range(Q):
   if np.any(W[:P,j]>0):st1[j]=1
  for i,j in edges:
   if i>=P or j>=Q or W[i,j]<=0:continue
   WW=W.copy();WW[i,j]=-1e6;alt,_=assign(WW);margin=best-alt
   if margin>v(r,'min_margin'):
    z=match.pop((i,j));assert abs(margin-v(z,'margin'))<1e-10
    marginrows.append([n,k,i,j,W[i,j],margin,abs(margin-v(z,'margin'))]);npass+=1;st0[i]=st1[j]=0
  assert not match and npass==int(r['matches'])
  for side,states in [(0,st0),(1,st1)]:
   for i,state in enumerate(states):assert all(int(z['status'])==state for z in gr[n,k,side,i])
  pairrows.append([n,k,1,best,npass,abs(best-v(r,'score'))])
  if k==0:assert any(1 in g[i] and 2 in h[j] for i,j in [(int(z['previous']),int(z['current'])) for z in ma[n,k]])
  if k==4:assert any(len(g[int(z['previous'])])==2 and v(z,'score')>1-1e-10 for z in ma[n,k])
  if k==5:assert all(st0[i]==1 for i,group in enumerate(g) if group in [[1],[2]])
for nm,hd,rows in [('oracle-eigen.csv',['n','snapshot','mode','lambda','reference','error','action','distance'],eigrows),('oracle-audits.csv',['n','pair','side','mode','action','distance','action_difference','distance_difference'],audrows),('oracle-assignment.csv',['n','pair','resolved','optimal_score','matches','score_error'],pairrows),('oracle-scores.csv',['n','pair','previous','current','score','eligible','error'],scorerows),('oracle-margins.csv',['n','pair','previous','current','score','margin','error'],marginrows),('oracle-provisional.csv',['n','pair','previous','current','score','margin','accepted','error'],provisionalrows)]:
 with open(p/nm,'w',newline='') as f:w=csv.writer(f);w.writerow(hd);w.writerows(rows)
print(f'{len(eigrows)} independent modes, {len(audrows)} mode audits, {len(pairrows)} assignments, {len(scorerows)} SVD scores, {len(provisionalrows)} verified provisional margins ({len(marginrows)} accepted)')
