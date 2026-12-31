"""Independent SciPy sparse objective/derivative, feasible projection and
small exhaustive 3-group material-fraction reference. No native solver calls."""
import pathlib,sys,csv,collections,math
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve
from scipy.linalg import eigvalsh
from scipy.optimize import brentq
d=pathlib.Path(sys.argv[1])
def grp(name,keys=("id",)):
 out=collections.defaultdict(list)
 for z in csv.DictReader(open(d/name)):out[tuple(z[k] for k in keys)].append(z)
 return out
def fl(rows,keys):return np.array([[float(z[k]) for k in keys] for z in rows])
def it(rows,keys):return np.array([[int(z[k]) for k in keys] for z in rows])
ns=grp("nodes.csv");cs=grp("cells.csv");gs=grp("groups.csv");ts=grp("trials.csv");ds=grp("trial_designs.csv",("id","trial"));ss=grp("summary.csv")
out=[];check=[]
for (id,),nrows in ns.items():
 x=fl(nrows,"xyz");w,u,lam=fl(nrows,["w","u","lambda"]).T
 cell=cs[(id,)];t=it(cell,"abcd");group=it(cell,["group"]).ravel();q,k,dk,dq=fl(cell,["q","k","dk","dq"]).T
 gdata=gs[(id,)];W,last_density=fl(gdata,["weight","fraction"]).T
 N=len(x);p=x[t];vol=abs(np.linalg.det(p[:,1:]-p[:,:1]))/6
 grad=np.linalg.inv(np.concatenate([np.ones((len(t),4,1)),p],axis=2))[:,1:,:]
 Ke=vol[:,None,None]*np.einsum("tki,tkj->tij",grad,grad)
 wij=np.bincount(t.ravel(),np.repeat(vol/(4*vol.sum()),4),N)
 assert max(abs(w-wij))<1e-14
 weights=np.bincount(group,vol,len(W))/vol.sum();assert max(abs(weights-W))<1e-14
 row=np.repeat(t,4,axis=1).ravel();col=np.tile(t,(1,4)).ravel()
 b=np.bincount(t.ravel(),np.repeat(vol*q/4,4),N)
 free=x[:,0]!=0
 def solve(density,adj=False):
  material=1+7*density[group]
  A=coo_matrix(((Ke*material[:,None,None]).ravel(),(row,col)),shape=(N,N)).tocsr()[free][:,free]
  # Shift the fixed reference temperature out of the solve independently.
  # The native absolute formulation instead includes eliminated columns.
  rise=np.zeros(N);rise[free]=spsolve(A,b[free])
  obj=300*w.sum()+w@rise
  if not adj:return obj
  l=np.zeros(N);l[free]=spsolve(A,w[free])
  gk=-np.einsum("ti,tij,tj->t",l[t],Ke,rise[t])
  gq=vol/4*l[t].sum(axis=1)
  g=np.bincount(group,7*gk,len(W))
  return obj,rise+300,l,gk,gq,g,A
 meta=ss[(id,)][0];budget=float(meta["budget"]);previous=None;accepted=0;maxtrialerr=0.;maxvolerr=0.
 for tr in ts[(id,)]:
  density=fl(ds[(id,tr["trial"])],["fraction"]).ravel()
  assert len(density)==len(W) and np.all(density>=0) and np.all(density<=1)
  vf=float(weights@density);assert abs(vf-budget)<1e-12 and abs(vf-float(tr["volume"]))<1e-12
  value=solve(density);native=float(tr["J"]);err=abs(value-native);assert err<2e-8,(id,tr["trial"],err)
  maxtrialerr=max(maxtrialerr,err);maxvolerr=max(maxvolerr,abs(vf-budget))
  if int(tr["accepted"]):
   if previous is not None:assert native<previous[0] and value<=previous[1]+2e-8
   previous=(native,value);accepted+=1
  check.append(dict(id=id,trial=tr["trial"],accepted=tr["accepted"],native_J=native,reference_J=value,volume=vf))
 assert accepted==int(meta["accepted"])+1 and len(ts[(id,)])==int(meta["evaluations"])
 J,ref,lref,gk,gq,g,A=solve(last_density,True)
 assert max(abs(u-ref))<2e-8 and max(abs(lam-lref))<2e-8
 assert max(abs(dk-gk))<2e-8 and max(abs(dq-gq))<2e-8
 assert abs(J-float(meta["final_J"]))<2e-8
 # Independent local projected-stationarity metric; initial scale retained.
 _,_,_,_,_,g0,_=solve(np.full(len(W),budget),True)
 def centered(a):return a/weights-a.sum()
 a0=centered(g0);a=centered(g);scale=max(np.max(abs(a0)),np.max(abs(a)),1. if np.max(abs(a0))==0 else 0.)
 y=last_density-a/scale
 if budget==0:project=np.zeros_like(y)
 elif budget==1:project=np.ones_like(y)
 else:
  root=brentq(lambda z:weights@np.clip(y-z,0,1)-budget,min(y)-1,max(y),xtol=1e-14)
  project=np.clip(y-root,0,1)
 metric=max(abs(project-last_density));assert abs(metric-float(meta["residual"]))<2e-6,(id,metric,meta["residual"])
 # Feasible central directional derivative in first/last interior group.
 interior=np.flatnonzero((last_density>1e-3)&(last_density<1-1e-3))
 fd_error=0.
 if len(interior)>1:
  i,j=interior[[0,-1]];v=np.zeros_like(last_density);v[i]=1;v[j]=-weights[i]/weights[j]
  h=min(1e-4,.2*min(last_density[i],1-last_density[i],last_density[j]/abs(v[j]),(1-last_density[j])/abs(v[j])))
  a,b2=last_density+h*v,last_density-h*v
  assert abs(weights@a-budget)<1e-12 and abs(weights@b2-budget)<1e-12
  fd=(solve(a)-solve(b2))/(2*h);fd_error=abs(fd-g@v);assert fd_error<2e-6
 exact_grid=float("nan");grid_count=0;continuum=float("nan");continuum_opt=float("nan");grid_design=""
 if id=="3_0":
  assert len(W)==3 and np.max(abs(weights-1/3))<1e-14
  best=np.inf
  for i in range(21):
   for j in range(21):
    l=30-i-j
    if 0<=l<=20:
     z=np.array([i,j,l])/20;val=solve(z);grid_count+=1
     if val<best:best=val;grid_design=";".join(map(str,z))
  exact_grid=best;assert J<=best+2e-8,(J,best)
  edges=np.linspace(0,1,4);weights_cont=((1-edges[:-1])**3-(1-edges[1:])**3)/3
  continuum=300+20*np.sum(weights_cont/(1+7*last_density))
  # Independent continuum optimum for the three fixed uniform slabs.
  root=brentq(lambda z:np.clip(np.sqrt(weights_cont)/z,1,8).mean()-4.5,1e-4,10)
  kval=np.clip(np.sqrt(weights_cont)/root,1,8)
  continuum_opt=300+20*np.sum(weights_cont/kval)
 ev=eigvalsh(A.toarray());assert ev[0]>0
 out.append(dict(id=id,groups=len(W),accepted=accepted-1,evaluations=len(ts[(id,)]),initial_J=float(meta["initial_J"]),final_J=J,max_trial_objective_error=maxtrialerr,max_volume_error=maxvolerr,max_forward_error=max(abs(u-ref)),max_adjoint_error=max(abs(lam-lref)),max_dk_error=max(abs(dk-gk)),max_dq_error=max(abs(dq-gq)),projected_residual=metric,fd_direction_error=fd_error,condition=ev[-1]/ev[0],grid_min=exact_grid,grid_cases=grid_count,grid_design=grid_design,continuum_at_design=continuum,continuum_opt=continuum_opt))
for name,rows in [("oracle.csv",out),("trial_oracle.csv",check)]:
 with open(d/name,"w") as f:
  wr=csv.DictWriter(f,fieldnames=list(rows[0]));wr.writeheader();wr.writerows(rows)
print("Independent layouts",len(out),"trial solves",len(check),"exhaustive grid designs",sum(r["grid_cases"] for r in out),"max objective discrepancy",max(r["max_trial_objective_error"] for r in out))
