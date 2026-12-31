import csv,pathlib,sys,collections,itertools
import numpy as np
from scipy.sparse import coo_matrix,diags
from scipy.sparse.linalg import spsolve
p=pathlib.Path(sys.argv[1])
def read(f):
 d=collections.defaultdict(list)
 for r in csv.DictReader(open(p/f)):d[int(r['id'])].append(r)
 return d
def v(r,k):return float(r[k])
def arr(rows,k):return np.array([v(r,k) for r in rows])
ss=read('summary.csv');nn=read('nodes.csv');cc=read('cells.csv');ff=read('faces.csv')
metrics=[];cellrows=[];facerows=[]
L=.02;d=.01
alpha=.5854101966249685;beta=.1381966011250105;Q=np.full((4,4),beta);np.fill_diagonal(Q,alpha)
for id,(s,) in ss.items():
 n=nn[id];c=cc[id];fs=ff[id];N=len(n);C=len(c)
 X=np.column_stack([arr(n,k) for k in ('x','y','z')]);T=arr(n,'T')
 elems=np.array([[int(r[k]) for k in ('a','b','c','d')] for r in c]);k=arr(c,'k');f=arr(c,'f')
 vols=[];qh=[];centers=[];I=[];J=[];Kv=[];rhs=np.zeros(N);inc=collections.defaultdict(list)
 for i,e in enumerate(elems):
  x=X[e];V=abs(np.linalg.det((x[1:]-x[0])/L))*L**3/6
  G=np.linalg.inv(np.c_[np.ones(4),x/L])[1:,:].T/L
  K=k[i]*V*(G@G.T);I.extend(np.repeat(e,4));J.extend(np.tile(e,4));Kv.extend(K.ravel());rhs[e]+=f[i]*V/4
  vols.append(V);qh.append(-k[i]*(T[e]-T[e][0])@G);centers.append(x.mean(axis=0))
  for j in range(4):inc[tuple(sorted(e[np.arange(4)!=j]))].append((i,j))
 vols=np.array(vols);qh=np.array(qh);centers=np.array(centers)
 A=coo_matrix((Kv,(I,J)),shape=(N,N)).tocsr();fixed=(X[:,2]==0)|(X[:,2]==L);bc=np.where(X[:,2]==0,300.,310.)
 u=np.zeros(N);u[fixed]=bc[fixed];u[~fixed]=spsolve(A[~fixed][:,~fixed],rhs[~fixed]-A[~fixed][:,fixed]@u[fixed])
 terr=np.max(abs(T-u));assert terr<1e-7
 face_order=sorted(inc);assert len(face_order)==len(fs)
 F0=[];F=[];W=[];Bi=[];Bj=[];Bv=[];nvec=[];areas=[];first=[];second=[];rawjump=0.;matjump=0.
 for j,(face,row) in enumerate(zip(face_order,fs)):
  assert tuple(int(row[k]) for k in ('a','b','c'))==face
  own=inc[face];i,opp=own[0];ii=own[1][0] if len(own)==2 else -1
  assert int(row['first'])==i and int(row['second'])==ii
  x=X[list(face)];normal=np.cross(x[1]-x[0],x[2]-x[0]);area=np.linalg.norm(normal)/2;normal/=2*area
  if normal@(X[elems[i,opp]]-x[0])>0:normal=-normal
  nvec.append(normal);areas.append(area);first.append(i);second.append(ii)
  assert np.linalg.norm(normal-np.array([v(row,k) for k in ('nx','ny','nz')]))<1e-12
  assert abs(area-v(row,'area'))<1e-15
  raw1=qh[i]@normal*area;raw2=qh[ii]@normal*area if ii>=0 else 0.
  assert abs(raw1-v(row,'raw_first'))<1e-9 and abs(raw2-v(row,'raw_second'))<1e-9
  Bi.append(i);Bj.append(j);Bv.append(1.)
  if ii>=0:
   Bi.append(ii);Bj.append(j);Bv.append(-1.)
   conductance=2/(1/k[i]+1/k[ii])*area/abs((centers[ii]-centers[i])@normal);pre=(raw1+raw2)/2
   rawjump=max(rawjump,abs(raw1-raw2)/area)
   if k[i]!=k[ii]:matjump=max(matjump,abs(raw1-raw2)/area)
  elif int(row['dirichlet']):
   conductance=k[i]*area/abs((centers[i]-x[0])@normal);pre=raw1
  else:
   conductance=0.;pre=0.;assert v(row,'flux')==0.
  W.append(conductance);F0.append(pre);F.append(v(row,'flux'))
 B=coo_matrix((Bv,(Bi,Bj)),shape=(C,len(fs))).tocsr();F=np.array(F);F0=np.array(F0);W=np.array(W)
 source=vols*f
 correction=spsolve(B@diags(W)@B.T,source-B@F0);Fref=F0+W*(B.T@correction)
 graph_err=np.max(abs(F-Fref));balance=B@F-source;assert graph_err<1e-8 and np.max(abs(balance))<1e-12
 assert abs(rawjump-v(s,'raw_jump'))<1e-5 and abs(matjump-v(s,'interface_jump'))<1e-5
 # Analytic exact piecewise quadratic temperature and linear heat flux.
 contrast=v(s,'contrast');f0=v(s,'source_scale');f1=.4*f0
 q0=(-10.-f0*d*d/2-(f0*d*d+f1*d*d/2)/contrast)/(d+d/contrast)
 def exact(z):
  return np.where(z<=d,q0+f0*z,q0+f0*d+f1*(z-d))
 Tmid=300.-q0*d-f0*d*d/2
 Tex=np.where(X[:,2]<=d,300.-q0*X[:,2]-f0*X[:,2]**2/2,Tmid-((q0+f0*d)*(X[:,2]-d)+f1*(X[:,2]-d)**2/2)/contrast)
 E=0.;Eq=0.;Gap=0.;maxtrace=0.;maxcell=0.;maxdiv=0.;max_rjump=0.;max_rmatjump=0.
 for i,(e,row) in enumerate(zip(elems,c)):
  x=X[e];pts=Q@x;xc=centers[i];qc=np.array([v(row,j) for j in ('qx','qy','qz')]);slope=v(row,'slope')
  qr=qc+slope*(pts-xc);qt=np.zeros((4,3));qt[:,2]=exact(pts[:,2]);q0h=qh[i]
  # independent degree-two quadrature (not centroid covariance formula)
  gap=vols[i]/(4*k[i])*np.sum((qr-q0h)**2)
  en=vols[i]/(4*k[i])*np.sum((qt-q0h)**2)
  er=vols[i]/(4*k[i])*np.sum((qr-qt)**2)
  Gap+=gap;E+=en;Eq+=er
  cg=abs(gap-v(row,'gap2'));maxcell=max(maxcell,cg);assert cg<1e-10
  maxdiv=max(maxdiv,abs(3*slope-f[i]))
  cellrows.append([id,i,en,gap,er,cg,abs(balance[i]),abs(3*slope-f[i])])
 for j,(face,row) in enumerate(zip(face_order,fs)):
  x=X[list(face)].mean(axis=0);errs=[];traces=[]
  for i in (first[j],second[j]):
   if i<0:continue
   rr=c[i];qc=np.array([v(rr,k) for k in ('qx','qy','qz')]);q=qc+v(rr,'slope')*(x-centers[i])
   # Both owners use same orientation normal_from_first.
   traces.append(q@np.array(nvec[j]));errs.append(abs(traces[-1]*areas[j]-F[j]))
  maxtrace=max(maxtrace,*errs)
  jump=abs(traces[0]-traces[1]) if len(traces)==2 else 0.
  max_rjump=max(max_rjump,jump)
  if second[j]>=0 and k[first[j]]!=k[second[j]]:max_rmatjump=max(max_rmatjump,jump)
  facerows.append([id,j,Fref[j],abs(F[j]-Fref[j]),max(errs),jump])
 assert maxtrace<1e-10 and maxdiv<1e-4
 assert abs(np.sqrt(Gap)-v(s,'gap'))<1e-10
 # Hypercircle equality applies with exact admissibility; allowance covers
 # native FE/graph/analytic roundoff. Source-free exact cases have tiny norms.
 assert Gap+1e-10>=E and abs(Gap-E-Eq)<1e-9
 net=sum(F[j] for j,row in enumerate(fs) if int(row['dirichlet']))
 assert abs(net-sum(source))<1e-10
 assert int(s['thermal_converged']) and int(s['graph_converged']) and int(s['balance_pass'])
 metrics.append([id,int(s['n']),contrast,f0,terr,np.max(abs(T-Tex)),np.sqrt(E),np.sqrt(Gap),np.sqrt(Eq),abs(Gap-E-Eq),graph_err,np.max(abs(balance)),maxtrace,maxdiv,maxcell,abs(net-sum(source)),max_rjump,max_rmatjump,np.sqrt(Gap/E) if E>1e-18 else float('nan')])
for nm,hd,rows in [('oracle-summary.csv',['id','n','contrast','source_scale','discrete_nodal_error','analytic_nodal_error','true_energy_error','constitutive_gap','reconstructed_flux_error','hypercircle_defect_W_K','graph_flux_error_W','max_balance_W','max_face_trace_W','max_divergence_error_W_m3','max_cell_gap_error_W_K','global_source_defect_W','max_reconstructed_jump_W_m2','max_material_reconstructed_jump_W_m2','effectivity'],metrics),('oracle-cells.csv',['id','cell','true_energy2_W_K','gap2_W_K','reconstructed_flux_error2_W_K','gap2_difference_W_K','balance_W','divergence_error_W_m3'],cellrows),('oracle-faces.csv',['id','face','independent_graph_flux_W','graph_flux_difference_W','normal_trace_error_W','normal_jump_W_m2'],facerows)]:
 with open(p/nm,'w',newline='') as file:writer=csv.writer(file);writer.writerow(hd);writer.writerows(rows)
print(f'{len(metrics)} independent layered FEM/face-graph solutions, {len(cellrows)} exact degree-two RT0 cell checks, {len(facerows)} normal-trace checks')
