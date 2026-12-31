import csv,sys
from pathlib import Path
from collections import defaultdict,Counter
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve
p=Path(sys.argv[1]);out=Path(sys.argv[2]);out.mkdir(exist_ok=True,parents=True)
def read(n):return list(csv.DictReader(open(p/n)))
def group(n,keys):
 d=defaultdict(list)
 for r in read(n):d[tuple(int(r[k])for k in keys)].append(r)
 return d
nodes=group('mesh_nodes.csv',['mesh']);cells=group('mesh_cells.csv',['mesh']);fields=group('fields.csv',['model','point']);snap=group('training_snapshots.csv',['mesh','sample'])
models={int(r['model']):r for r in read('models.csv')};summary=read('summary.csv')
mesh_cache={}
def mesh_data(m):
 if m in mesh_cache:return mesh_cache[m]
 ns=nodes[(m,)];cs=cells[(m,)];P=np.array([[float(r[k])for k in ('x','y','z')]for r in ns]);C=np.array([[int(r[k])for k in ('a','b','c','d')]for r in cs])
 G0=np.transpose(P[C[:,1:]]-P[C[:,0,None]],(0,2,1));inv=np.linalg.inv(G0)
 vol=abs(np.linalg.det(G0))/6;G=np.concatenate((-inv.sum(axis=1)[:,None,:],inv),axis=1)
 K=vol[:,None,None]*np.einsum('eid,ejd->eij',G,G)
 row=np.repeat(C,4,axis=1).ravel();col=np.tile(C,(1,4)).ravel()
 def mat(k):return coo_matrix(((K*k[:,None,None]).ravel(),(row,col)),shape=(len(P),len(P))).tocsr()
 def load(q):
  v=np.zeros(len(P));local=np.broadcast_to((vol*q/4)[:,None],(len(C),4));np.add.at(v,C.ravel(),local.ravel());return v
 E=np.array([[float(r[k])for r in cs]for k in ('sigma0','sigma1')]);T=np.array([[float(r[k])for r in cs]for k in ('k0','k1')]);Q=np.array([[float(r[k])for r in cs]for k in ('q0','q1')])
 ef=np.array([int(r['e_fixed'])for r in ns],bool);tf=np.array([int(r['t_fixed'])for r in ns],bool);lift=np.array([float(r['lift'])for r in ns])
 mesh_cache[m]=(P,C,vol,G,mat,load,E,T,Q,ef,tf,lift);return mesh_cache[m]
def basis_from_native(m,rank_e,rank_t,ntrain):
 P,C,vol,G,mat,load,E,T,Q,ef,tf,lift=mesh_data(m)
 def orthog(vectors,rank):
  basis=[]
  for x in vectors:
   x=x.copy();original=np.linalg.norm(x)
   if not original or len(basis)==rank:continue
   for _ in range(2):
    for q in basis:x-=np.dot(x,q)*q
   length=np.linalg.norm(x)
   if length>1e-10*original:basis.append(x/length)
  return np.array(basis).T
 ve=[];te=[]
 for i in range(ntrain):
  rows=snap[(m,i)];ve.append(np.array([float(a['V_unit'])for a in rows])-lift);te.append(np.array([float(a['T_rise'])for a in rows]))
 return orthog(ve,rank_e),orthog(te,rank_t)
rb_cache={}
records=[];stats=defaultdict(float);counts=Counter();full_cache={}
for r in summary:
 m=int(r['mesh']);mod=int(r['model']);pt=int(r['point']);status=int(r['status'])
 if pt==17:
  assert status==1 and (mod,pt)not in fields
  records.append([mod,m,pt,status,'','','','','','','','','','','','']);counts['ood']+=1;continue
 P,C,vol,G,mat,load,E,T,Q,ef,tf,lift=mesh_data(m)
 ew=np.array([float(r[k])for k in ('e0','e1')]);tw=np.array([float(r[k])for k in ('k0','k1')]);qw=np.array([float(r[k])for k in ('q0','q1')]);drive=float(r['drive'])
 sg=ew@E;kt=tw@T;qbase=qw@Q;A=mat(sg);B=mat(kt);base=load(qbase)
 def joule(v):
  grad=np.einsum('ei,eid->ed',v[C],G);density=sg*np.sum(grad**2,axis=1)
  return density,load(density)
 key=(m,pt)
 if key not in full_cache:
  V=drive*lift.copy();V[~ef]=spsolve(A[~ef][:,~ef],-A[~ef][:,ef]@V[ef])
  j,fj=joule(V);b=base+fj;theta=np.zeros(len(P));theta[~tf]=spsolve(B[~tf][:,~tf],b[~tf])
  full_cache[key]=(V,theta,np.sum(j*vol))
 V,theta,fullJ=full_cache[key]
 rows=fields[(mod,pt)];Vr=np.array([float(a['V_rom'])for a in rows]);Tr=np.array([float(a['T_rise_rom'])for a in rows]);Vn=np.array([float(a['V_full'])for a in rows]);Tn=np.array([float(a['T_rise_full'])for a in rows])
 ev=np.max(abs(Vn-V));et=np.max(abs(Tn-theta));assert max(ev,et)<1e-8,(mod,pt,ev,et)
 verror=np.max(abs(Vr-V));terror=np.max(abs(Tr-theta))
 j,fj=joule(Vr);rhs=base+fj;er=A@Vr;tr=B@Tr-rhs
 eres=np.linalg.norm(er[~ef]);erhs=np.linalg.norm((A@(drive*lift))[~ef]);tres=np.linalg.norm(tr[~tf]);trhs=np.linalg.norm(rhs[~tf])
 elimit=max(1e-12,.001*erhs);tlimit=max(1e-12,.001*trhs)
 expect=0 if eres<=elimit and tres<=tlimit else 2
 assert expect==status,(mod,pt,expect,status)
 # Residual values near roundoff compared in absolute units, plus relative
 # scale for rejected fields. Independently assembled sparse matrices.
 err_e=abs(eres-float(r['eres']));err_t=abs(tres-float(r['tres']))
 assert err_e<1e-11 and err_t<1e-11
 pJ=np.sum(j*vol);power=np.dot(Vr[ef],er[ef]);cur=-er[ef].sum();gen=rhs.sum();wall=-tr[tf].sum()
 power_error=max(abs(pJ-float(r['joule'])),abs(power-float(r['terminal_work'])),abs(gen-float(r['total_heat'])),abs(wall-float(r['wall_heat'])))
 current_error=abs(cur-float(r['terminal_current']))
 assert power_error<1e-11 and current_error<1e-11
 assert abs(float(r['full_joule'])-fullJ)<1e-10
 # Independent projected solution on exported native full-order snapshots
 # for the representative N=4 mesh. Direct actual Joule source instead of
 # the native precontracted quadratic tensor.
 rbv=rbt=''
 if m==4:
  if mod not in rb_cache:
   mm=models[mod];rb_cache[mod]=basis_from_native(m,int(mm['rank_e']),int(mm['rank_t']),int(mm['training_samples']))
  U,W=rb_cache[mod]
  z=np.linalg.solve(U.T@A@U,-U.T@(A@lift))
  v=drive*(lift+U@z)
  jd,fd=joule(v)
  y=np.linalg.solve(W.T@B@W,W.T@(base+fd));tt=W@y
  rbv=np.max(abs(v-Vr));rbt=np.max(abs(tt-Tr))
  assert rbv<1e-7 and rbt<1e-7,(mod,pt,rbv,rbt)
  stats['independent_galerkin_voltage']=max(stats['independent_galerkin_voltage'],rbv)
  stats['independent_galerkin_thermal']=max(stats['independent_galerkin_thermal'],rbt)
 if status==0 and pt!=16:
  stats['accepted_max_voltage_error']=max(stats['accepted_max_voltage_error'],verror)
  stats['accepted_max_temperature_error']=max(stats['accepted_max_temperature_error'],terror)
 if pt==16:
  assert status==0 and np.max(abs(Vr))==0 and np.max(abs(Tr))==0
  counts['dark']+=1
 else:counts['accepted' if status==0 else 'rejected']+=1
 for k,v in [('native_full_voltage',ev),('native_full_temperature',et),('electrical_residual_discrepancy_A',err_e),('thermal_residual_discrepancy_W',err_t),('power_discrepancy_W',power_error),('current_discrepancy_A',current_error),('joule_projection_defect',float(r['projection_defect']))]:
  stats[k]=max(stats[k],v)
 records.append([mod,m,pt,status,ev,et,verror,terror,err_e,err_t,power_error,current_error,abs(power-pJ),abs(gen-wall),rbv,rbt])
with open(out/'reference.csv','w')as f:
 w=csv.writer(f);w.writerow(['model','mesh','point','status','native_full_V_max','native_full_T_max','rom_V_error','rom_T_error','residual_e_A_diff','residual_t_W_diff','power_W_diff','current_A_diff','rom_terminal_joule_defect_W','rom_heat_balance_defect_W','independent_galerkin_V','independent_galerkin_T']);w.writerows(records)
print('predictions',len(records),'counts',dict(counts),'max independent stats',dict(stats))
for mod,mm in models.items():
 a=[r for r in records if r[0]==mod and r[2]<16]
 print('model',mod,'ranks',mm['rank_e'],mm['rank_t'],'accepted',sum(r[3]==0 for r in a),'Vmax',max(r[6]for r in a),'Tmax',max(r[7]for r in a))
