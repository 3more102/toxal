import csv,sys,os,collections
for k in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS"):os.environ[k]="1"
from pathlib import Path
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve,eigsh
p=Path(sys.argv[1]);out=Path(sys.argv[2]);out.mkdir(exist_ok=True,parents=True)
def tab(n):return list(csv.DictReader(open(p/n)))
def group(n,key):d=collections.defaultdict(list);[d[int(r[key])].append(r)for r in tab(n)];return d
nodes=group('nodes.csv','mesh');cells=group('cells.csv','mesh');fields=group('fields.csv','case');coefs=group('coefficients.csv','case')
cache={};records=[];maxnative=0.;falsepass=0;statuses=collections.Counter();worst=collections.defaultdict(float);minratio=collections.defaultdict(lambda:float('inf'))
for a in tab('summary.csv'):
 c,m,var,pt=(int(a[k])for k in ('case','mesh','variant','point'));drive=float(a['drive'])
 ns=nodes[m];cs=cells[m];P=np.array([[float(r[k])for k in ('x','y','z')]for r in ns]);C=np.array([[int(r[k])for k in ('a','b','c','d')]for r in cs])
 ef=np.array([int(r['ef'])for r in ns],bool);tf=np.array([int(r['tf'])for r in ns],bool);lift=np.array([float(r['lift'])for r in ns])
 G0=np.transpose(P[C[:,1:]]-P[C[:,0,None]],(0,2,1));inv=np.linalg.inv(G0);vol=abs(np.linalg.det(G0))/6;G=np.concatenate((-inv.sum(axis=1)[:,None,:],inv),axis=1)
 K=vol[:,None,None]*np.einsum('eid,ejd->eij',G,G);row=np.repeat(C,4,axis=1).ravel();col=np.tile(C,(1,4)).ravel()
 def mat(k):return coo_matrix(((K*k[:,None,None]).ravel(),(row,col)),shape=(len(P),len(P))).tocsr()
 def load(q):
  v=np.zeros(len(P));np.add.at(v,C.ravel(),np.repeat(vol*q/4,4));return v
 sigma,k,base=(np.array([float(r[name])for r in coefs[c]])for name in ('sigma','k','base'));A=mat(sigma);B=mat(k);q0=load(base)
 def joule(v):
  grad=np.einsum('ei,eid->ed',v[C],G);density=sigma*np.sum(grad**2,axis=1);return density,load(density)
 key=(m,pt)
 if key not in cache:
  Ae=A[~ef][:,~ef];Bt=B[~tf][:,~tf]
  V=drive*lift.copy();V[~ef]=spsolve(Ae,-A[~ef][:,ef]@V[ef]);j,fj=joule(V)
  T=np.zeros(len(P));T[~tf]=spsolve(Bt,(q0+fj)[~tf])
  lamE=eigsh(Ae,k=1,which='SA',v0=np.ones(Ae.shape[0]),tol=1e-10,return_eigenvectors=False)[0]
  lamT=eigsh(Bt,k=1,which='SA',v0=np.ones(Bt.shape[0]),tol=1e-10,return_eigenvectors=False)[0]
  cache[key]=V,T,j,fj,lamE,lamT
 V,T,j,fj,lamE,lamT=cache[key]
 q=fields[c];vr,tr,vn,tn=(np.array([float(r[k])for r in q])for k in ('V_trial','T_trial','V_full','T_full'))
 maxnative=max(maxnative,np.max(abs(vn-V)),np.max(abs(tn-T)))
 ev=vr-V;et=tr-T;jr,fr=joule(vr);rv=A@vr;rt=B@tr-q0-fr
 actual=dict(rE=np.linalg.norm(rv[~ef]),rT=np.linalg.norm(rt[~tf]),
   Vbound=np.linalg.norm(ev),Tbound=np.linalg.norm(et),Ebound=np.sqrt(max(0.,np.dot(ev,A@ev))),Tenergy=np.sqrt(max(0.,np.dot(et,B@et))),
   Pupper=np.dot(jr,vol),joule_l1=np.dot(abs(j-jr),vol),joule_load=np.linalg.norm((fj-fr)[~tf]),coupled_rT=np.linalg.norm((B@tr-q0-fj)[~tf]))
 assert lamE>=float(a['lambdaE']) and lamT>=float(a['lambdaT'])
 for k,v in actual.items():
  bound=float(a[k]);tol=2e-10 if k in ['Vbound','Tbound'] else 2e-13
  assert v<=bound+tol,(c,k,v,bound)
  if v>1e-15:minratio[k]=min(minratio[k],bound/v);worst[k]=max(worst[k],bound/v)
 within=float(a['Vbound'])<=float(a['Vtol']) and float(a['Tbound'])<=float(a['Ttol'])
 assert int(a['cert_status'])==(0 if within else 1)
 if within:assert actual['Vbound']<=float(a['Vtol'])+1e-10 and actual['Tbound']<=float(a['Ttol'])+1e-10
 if var>=2:
  assert not within and float(a['rT'])/float(a['lambdaT'])<float(a['Ttol'])
  if actual['Tbound']>float(a['Ttol']):falsepass+=1
 statuses[(var,int(a['cert_status']))]+=1
 records.append(dict(case=c,mesh=m,variant=var,point=pt,actual_voltage_l2=actual['Vbound'],voltage_upper=float(a['Vbound']),actual_temperature_l2=actual['Tbound'],temperature_upper=float(a['Tbound']),actual_electrical_energy=actual['Ebound'],electrical_energy_upper=float(a['Ebound']),actual_thermal_energy=actual['Tenergy'],thermal_energy_upper=float(a['Tenergy']),actual_joule_l1=actual['joule_l1'],joule_l1_upper=float(a['joule_l1']),actual_joule_load=actual['joule_load'],joule_load_upper=float(a['joule_load']),actual_rE=actual['rE'],rE_upper=float(a['rE']),actual_rT=actual['rT'],rT_upper=float(a['rT']),actual_coupled_rT=actual['coupled_rT'],coupled_rT_upper=float(a['coupled_rT']),electrical_min_eigen=lamE,electrical_lower=float(a['lambdaE']),thermal_min_eigen=lamT,thermal_lower=float(a['lambdaT']),thermal_only_bound=float(a['rT'])/float(a['lambdaT']),status=int(a['cert_status'])))
assert maxnative<1e-8
with open(out/'reference.csv','w')as f:
 wr=csv.DictWriter(f,fieldnames=records[0].keys());wr.writeheader();wr.writerows(records)
print('cases',len(records),'native full max independent diff',maxnative,'status',statuses,'true thermal-only false passes prevented',falsepass)
print('minimum observed upper/actual ratios (floating sparse reference)',dict(minratio))
print('maximum observed upper/actual ratios (floating sparse reference)',dict(worst))
print('high rank max actual voltage/temp',max(r['actual_voltage_l2']for r in records if r['variant']==1),max(r['actual_temperature_l2']for r in records if r['variant']==1))
