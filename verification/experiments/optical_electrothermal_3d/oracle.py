import csv,itertools,sys,cmath
from pathlib import Path
from collections import defaultdict
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve
from scipy.spatial import ConvexHull
from scipy.integrate import solve_ivp
from scipy.optimize import root
p=Path(sys.argv[1]);out=Path(sys.argv[2]);out.mkdir(exist_ok=True,parents=True)
L=1e-6
def read(n):return list(csv.DictReader(open(p/n)))
def group(n):
 d=defaultdict(list)
 for a in read(n):d[int(a['id'])].append(a)
 return d
nodes=group('nodes.csv');cells=group('cells.csv');sources=group('source.csv');optical=group('optical.csv');terminals=group('terminals.csv')
I=np.eye(3);comb=np.array(list(itertools.combinations(range(6),3)))
def cut(tet,lo,hi):
 if tet[:,2].min()>=lo-1e-15 and tet[:,2].max()<=hi+1e-15:return 1.,np.full(4,.25)
 B=tet[1:,2]-tet[0,2]
 A=np.vstack([-I,np.ones((1,3)),B,-B]);b=np.r_[np.zeros(3),1.,hi-tet[0,2],tet[0,2]-lo]
 mat=A[comb];det=np.linalg.det(mat);g=abs(det)>1e-14
 pts=np.linalg.solve(mat[g],b[comb[g]][:,:,None])[:,:,0]
 pts=pts[np.all(pts@A.T<=b+3e-12,axis=1)]
 if len(pts)<4:return 0.,np.zeros(4)
 _,ii=np.unique(np.round(pts,12),axis=0,return_index=True);pts=pts[ii]
 if len(pts)<4 or np.linalg.matrix_rank(pts-pts.mean(0),tol=1e-11)<3:return 0.,np.zeros(4)
 hull=ConvexHull(pts);center=pts.mean(0);f=0.;moment=np.zeros(4)
 for face in hull.simplices:
  u=pts[face];v=abs(np.linalg.det(u-center));f+=v
  moment+=v*(np.r_[1-center.sum(),center]+np.column_stack((1-u.sum(1),u)).sum(0))/4
 return f,moment
cache={}
def geom(P,con,zfaces):
 key=(P.tobytes(),con.tobytes())
 if key in cache:return cache[key]
 q=P[con];A=np.transpose(q[:,1:]-q[:,:1],(0,2,1));inv=np.linalg.inv(A);vol=abs(np.linalg.det(A))*L**3/6
 G=np.concatenate((-inv.sum(axis=1)[:,None,:],inv),axis=1)/L
 K=vol[:,None,None]*np.einsum('eid,ejd->eij',G,G)
 fractions=np.zeros((len(con),3));M=np.zeros((len(con),3,4));checks=0
 for j,t in enumerate(q):
  for a in range(3):
   if t[:,2].min()>=zfaces[a+1]+1e-14 or t[:,2].max()<=zfaces[a]-1e-14:continue
   f,v=cut(t,zfaces[a],zfaces[a+1]);fractions[j,a]=f;M[j,a]=v;checks+=int(f>0)
  assert abs(fractions[j].sum()-1)<1e-9 and np.max(abs(M[j].sum(0)-.25))<1e-9
 row=np.repeat(con,4,axis=1).ravel();col=np.tile(con,(1,4)).ravel()
 cache[key]=vol,G,K,fractions,M,row,col,checks
 return cache[key]
def mat(K,row,col,n,sigma):
 return coo_matrix(((K*sigma[:,None,None]).ravel(),(row,col)),shape=(n,n)).tocsr()
def assemble_load(con,n,local):
 f=np.zeros(n);np.add.at(f,con.ravel(),local.ravel());return f
def optical_ref(op,illum):
 matx=np.eye(2,dtype=complex);k=2*np.pi/650e-9
 for a in op:
  eps=complex(float(a['eps_re']),float(a['eps_im']));n=cmath.sqrt(eps);th=k*n*(float(a['hi'])-float(a['lo']))
  matx=np.array([[cmath.cos(th),1j*cmath.sin(th)/n],[1j*n*cmath.sin(th),cmath.cos(th)]])@matx
 u=matx@np.array([1,1]);v=matx@np.array([1,-1]);r=(1.35*u[0]-u[1])/(v[1]-1.35*v[0]);t=u[0]+r*v[0]
 R=abs(r)**2;T=1.35*abs(t)**2
 return R,T,1-R-T
def continuum(zfaces,q,beta,voltage,base):
 # dimensionless z, current parameter jbar = J*L/sigma_ref. Thermal
 # ODE retains source Cartesian slab averaging, not subcell optical fields.
 def integrate(a,b,keep=False):
  Y=np.array([300.,a,0.]);parts=[]
  for j,heat in enumerate(q):
   def ode(x,y):
    f=1+beta*(y[0]-300.)
    return [y[1],-((heat+base)*L**2+1000*b*b/f)/1.7,b/f]
   sol=solve_ivp(ode,(zfaces[j],zfaces[j+1]),Y,method='DOP853',rtol=1e-12,atol=1e-12,max_step=.03,dense_output=keep)
   assert sol.success;Y=sol.y[:,-1]
   if keep:parts.append((zfaces[j],zfaces[j+1],sol.sol))
  return Y,parts
 def residual(x):
  y,_=integrate(*x);return [y[0]-300.,100*(y[2]-voltage)]
 r=root(residual,[20.,voltage],tol=1e-10)
 assert np.linalg.norm(residual(r.x))<1e-8,(beta,voltage,r.message)
 _,parts=integrate(*r.x,keep=True)
 def sample(z):
  out=np.zeros((3,len(z)))
  for lo,hi,sol in parts:
   mask=(z>=lo-1e-12)&(z<=hi+1e-12);out[:,mask]=sol(np.clip(z[mask],lo,hi))
  return out
 return sample
records=[];cont_cache={}
stats=defaultdict(float);counts=defaultdict(int)
for s in read('summary.csv'):
 i=int(s['id']);n=int(s['N']);variant=int(s['variant']);beta=float(s['beta']);voltage=0. if variant==4 else .2
 rr=nodes[i];cc=cells[i];ss=sources[i];oo=optical[i]
 P=np.array([[float(a[k])/L for k in ('x','y','z')]for a in rr]);con=np.array([[int(a[k])for k in ('a','b','c','d')]for a in cc])
 qcart=np.array([float(a['q_W_m3'])for a in ss]).reshape(3,9)
 assert np.max(abs(qcart-qcart[:,0,None]))<max(1.,np.max(abs(qcart))*1e-14)
 q=qcart[:,0];zfaces=np.array([float(ss[j*9]['z0'])/L for j in range(3)]+[float(ss[-1]['z1'])/L])
 vol,G,K,fac,M,row,col,chk=geom(P,con,zfaces);counts['positive_axial_intersections']+=chk
 actual=np.array([float(a['optical_load_W'])for a in rr]);avg=np.array([float(a['optical_average_W_m3'])for a in cc])
 loads=assemble_load(con,len(P),np.einsum('esj,s->ej',M,q)*vol[:,None])
 avg_ref=fac@q;den=max(np.max(abs(loads)),1e-300)
 err_load=np.max(abs(loads-actual))/den;err_avg=np.max(abs(avg-avg_ref))/max(1e-300,np.max(abs(avg)))
 assert err_load<1e-8 and err_avg<1e-8,(i,err_load,err_avg)
 # Independent optical source mapping from native FEM slab absorptance.
 lo=np.array([float(a['lo'])for a in oo]);hi=np.array([float(a['hi'])for a in oo]);a=np.array([float(x['absorption'])for x in oo])
 illum=0. if variant==4 else 2e8
 calcq=np.array([illum*np.sum(a*np.maximum(0,np.minimum(v,hi)-np.maximum(u,lo))/(hi-lo))/(v-u)for u,v in zip(zfaces[:-1]*L,zfaces[1:]*L)])
 qerr=np.max(abs(calcq-q))/max(1e-300,np.max(abs(q)));assert qerr<1e-11
 exactR,exactT,exactA=optical_ref(oo,illum)
 oe=max(abs(exactR-float(s['R'])),abs(exactT-float(s['T'])),abs(exactA-float(s['A'])))
 assert oe<.1,(i,oe)
 Vnat=np.array([float(a['V'])for a in rr]);Tnat=np.array([float(a['T_K'])for a in rr]);Tused=np.array([float(a['T_used_K'])for a in rr])
 sigma=np.array([float(a['sigma_S_m'])for a in cc]);jnat=np.array([float(a['joule_W_m3'])for a in cc]);base=np.array([float(a['base_W_m3'])for a in cc])
 fix=(P[:,2]==0)|(P[:,2]==1);free=~fix;Vfixed=voltage*P[:,2]
 Kt=mat(K,row,col,len(P),np.full(len(con),1.7));Ktff=Kt[free][:,free];base_load=assemble_load(con,len(P),np.broadcast_to((vol*base/4)[:,None],(len(con),4)))
 def dc(sig):
  A=mat(K,row,col,len(P),sig);v=Vfixed.copy();v[free]=spsolve(A[free][:,free],-A[free][:,fix]@v[fix])
  grad=np.einsum('ei,eid->ed',v[con],G)
  j=sig*np.sum(grad**2,axis=1)
  return v,j,A@v
 def heat(j):
  load=loads+base_load+assemble_load(con,len(P),np.broadcast_to((vol*j/4)[:,None],(len(con),4)))
  T=np.full(len(P),300.);T[free]+=spsolve(Ktff,load[free])
  return T,load
 V,j,reaction=dc(sigma);T,force=heat(j)
 verr=np.max(abs(V-Vnat));terr=np.max(abs(T-Tnat));jerr=np.max(abs(j-jnat))/max(np.max(abs(j)),1e-300)
 tpower=np.sum(V[fix]*reaction[fix]);Jpower=np.sum(j*vol);KCL=-reaction[fix].sum()
 heatreaction=force-Kt@(T-300.);wall=heatreaction[fix].sum()
 maxterm=max(abs(-reaction[int(r['node'])]-float(r['outward_A']))for r in terminals[i])
 assert verr<1e-9 and terr<1e-6 and jerr<1e-7 and abs(tpower-Jpower)<1e-12 and abs(wall-force.sum())<1e-12,(i,verr,terr,jerr)
 assert abs(tpower-float(s['terminal_power_W']))<1e-11 and abs(Jpower-float(s['joule_W']))<1e-11
 assert abs(wall-float(s['thermal_wall_W']))<1e-11 and maxterm<1e-10
 lawerr=np.max(abs(sigma-1000*(1+beta*(Tused[con].mean(1)-300))))/1000.
 assert lawerr<1e-12
 # Independent nonlinear fixed point starts from optical-only temperature
 # and solves using SciPy direct sparse matrices, not native Picard/CG.
 closeT='';closeJ='';rms='';Vrms=''
 if int(s['status'])==0:
  F,_=heat(np.zeros(len(con)))
  for iteration in range(100):
   sg=1000*(1+beta*(F[con].mean(1)-300));v,jj,rr=dc(sg);U,_=heat(jj)
   if np.max(abs(U-F))<1e-9:break
   F=.7*U+.3*F
  else:raise RuntimeError('independent fixed point cap')
  closeT=np.max(abs(U-Tnat));closeJ=abs(np.sum(jj*vol)-float(s['joule_W']))
  assert closeT<2e-6 and closeJ<1e-11,(i,closeT,closeJ)
  key=(tuple(q),beta,voltage,float(base[0]))
  if key not in cont_cache:cont_cache[key]=continuum(zfaces,q,beta,voltage,base[0])
  ref=cont_cache[key](P[:,2])
  rms=np.sqrt(np.mean((Tnat-ref[0])**2));Vrms=np.sqrt(np.mean((Vnat-ref[2])**2))
  stats['feedback_field_K']=max(stats['feedback_field_K'],closeT)
  stats['feedback_power_W']=max(stats['feedback_power_W'],closeJ)
 for k,v in [('load_rel',err_load),('average_rel',err_avg),('cartesian_source_rel',qerr),('potential_V',verr),('temperature_K',terr),('joule_rel',jerr),('max_terminal_A',maxterm),('independent_KCL_A',abs(KCL)),('dc_power_defect_W',abs(tpower-Jpower)),('thermal_defect_W',abs(wall-force.sum())),('law_rel',lawerr),('optical_continuum_error',oe)]:
  stats[k]=max(stats[k],float(v))
 records.append([i,n,s['skew'],beta,s['optical_n'],variant,s['status'],err_load,err_avg,qerr,verr,terr,jerr,maxterm,abs(KCL),abs(tpower-Jpower),abs(wall-force.sum()),lawerr,oe,closeT,closeJ,rms,Vrms])
 print('case',i,'n',n,'variant',variant,'T',terr,'full feedback',closeT,'continuum RMS',rms,'optical error',oe,flush=True)
with open(out/'reference.csv','w')as f:
 w=csv.writer(f);w.writerow(['id','N','skew','beta','optical_n','variant','status','load_relative','cell_average_relative','cartesian_source_relative','potential_error_V','thermal_error_K','joule_relative','terminal_A_error','independent_KCL_A','independent_dc_defect_W','independent_thermal_defect_W','material_law_relative','optical_continuum_error','feedback_thermal_error_K','feedback_joule_error_W','continuum_T_RMS_K','continuum_V_RMS_V']);w.writerows(records)
print('independent cases',len(records),'positive axial cuts',counts['positive_axial_intersections'],'max errors',dict(stats))
for skew in [0,1]:
 for beta in [-.01,0.,.01]:
  rr=[r for r in records if r[2]==str(skew)and r[3]==beta and r[5]==0]
  print('thermal refinement',skew,beta,'RMS',rr[0][-2],rr[-1][-2],'ratio',rr[0][-2]/rr[-1][-2])
a=[r for r in records if r[5]==3]
print('optical refinement 16->128',a[0][18],a[-1][18],'ratio',a[0][18]/a[-1][18])
# VTK scalar values and connectivity: index visualization of actual mesh.
v=(p/'coupled_coupon.vtk').read_text().splitlines();s=next(r for r in read('summary.csv')if r['N']=='8' and r['skew']=='1' and float(r['beta'])==.01 and r['variant']=='0');i=int(s['id'])
N=len(nodes[i]);C=len(cells[i]);assert f'POINTS {N} double' in v and f'CELLS {C} {5*C}' in v
for label,k in [('voltage_V','V'),('temperature_K','T_K'),('optical_load_W','optical_load_W')]:
 j=v.index(f'SCALARS {label} double 1')+2
 assert np.array_equal(np.array(list(map(float,v[j:j+N]))),np.array([float(r[k])for r in nodes[i]]))
for label,k in [('sigma_S_m','sigma_S_m'),('joule_W_m3','joule_W_m3'),('optical_average_W_m3','optical_average_W_m3')]:
 j=v.index(f'SCALARS {label} double 1')+2
 assert np.array_equal(np.array(list(map(float,v[j:j+C]))),np.array([float(r[k])for r in cells[i]]))
print('VTK exact scalar data',3*N+3*C)
