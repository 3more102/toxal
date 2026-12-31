import csv,sys,itertools,math,cmath
from pathlib import Path
from collections import defaultdict
import numpy as np
from scipy.spatial import ConvexHull
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve
p=Path(sys.argv[1]);out=Path(sys.argv[2]);out.mkdir(exist_ok=True,parents=True)
def read(n):return list(csv.DictReader(open(p/n)))
summ=read('summary.csv');nod=defaultdict(list);cell=defaultdict(list);source=defaultdict(list);optic=defaultdict(list)
for name,d in [('nodes.csv',nod),('cells.csv',cell),('source.csv',source),('optical.csv',optic)]:
 for r in read(name):d[int(r['case'])].append(r)
comb=np.array(list(itertools.combinations(range(10),3)))
I=np.eye(3)
def intersect(tet,lo,hi):
 if np.all(tet>=lo-1e-15) and np.all(tet<=hi+1e-15):return 1.,np.full(4,.25)
 B=(tet[1:]-tet[0]).T
 A=np.vstack([-I,np.ones((1,3)),B,-B]);b=np.concatenate([np.zeros(3),[1],hi-tet[0],tet[0]-lo])
 # Enumerate all intersections of three supporting halfspaces (an
 # independent convex-geometry construction, no native face clipping).
 mat=A[comb];det=np.linalg.det(mat);good=abs(det)>1e-15
 pts=np.linalg.solve(mat[good],b[comb[good]][:,:,None])[:,:,0]
 pts=pts[np.all(pts@A.T<=b+3e-12,axis=1)]
 if len(pts)<4:return 0.,np.zeros(4)
 _,ix=np.unique(np.round(pts,12),axis=0,return_index=True);pts=pts[ix]
 if len(pts)<4 or np.linalg.matrix_rank(pts-pts.mean(axis=0),tol=1e-11)<3:return 0.,np.zeros(4)
 hull=ConvexHull(pts);ctr=pts.mean(axis=0);f=0;mom=np.zeros(4)
 for face in hull.simplices:
  q=pts[face];v=abs(np.linalg.det(q-ctr));f+=v
  bc=np.append(1-ctr.sum(),ctr);bb=np.column_stack((1-q.sum(axis=1),q))
  mom+=v*(bc+bb.sum(axis=0))/4
 return f,mom
rows=[];counts=defaultdict(int)
for r in summ:
 cid=int(r['case']);L=float(r['L']);N=int(r['N']);kind=int(r['kind']);xyz=np.array([[float(v[k]) for k in 'xyz'] for v in nod[cid]])
 P=xyz/L;ids=np.array([[int(v[k]) for k in ('n0','n1','n2','n3')] for v in cell[cid]]);q=np.array([float(v['q_W_m3']) for v in source[cid]])
 lo=np.array([[float(v[k]) for k in ('x0','y0','z0')] for v in source[cid]])/L;hi=np.array([[float(v[k]) for k in ('x1','y1','z1')] for v in source[cid]])/L
 covered=np.zeros(len(q));loads=np.zeros(len(xyz));density=np.zeros(len(ids));rowsK=[];colsK=[];valK=[]
 for j,t in enumerate(ids):
  points=P[t];M=(points[1:]-points[0]).T;vol=abs(np.linalg.det(M))*L**3/6
  G=np.vstack([-np.linalg.inv(M).sum(axis=0),np.linalg.inv(M)])/L
  Ke=1.7*vol*G@G.T
  rowsK.extend(np.repeat(t,4));colsK.extend(np.tile(t,4));valK.extend(Ke.ravel())
  possible=np.where(np.all((hi>points.min(axis=0)+1e-14)&(lo<points.max(axis=0)-1e-14),axis=1))[0]
  sumf=0;sm=np.zeros(4)
  for a in possible:
   frac,m=intersect(points,lo[a],hi[a]);sumf+=frac;sm+=m
   if frac>0:
    covered[a]+=frac*vol;density[j]+=frac*q[a];loads[t]+=q[a]*vol*m;counts['positive']+=1
  assert abs(sumf-1)<1e-9 and np.max(abs(sm-.25))<1e-9,(cid,j,sumf,sm)
 native_load=np.array([float(v['load_W']) for v in nod[cid]]);native_q=np.array([float(v['q_W_m3']) for v in cell[cid]])
 native_cover=np.array([float(v['covered_m3']) for v in source[cid]])
 load_err=np.max(abs(loads-native_load))/max(1e-300,np.max(abs(loads)))
 cell_err=np.max(abs(density-native_q))/max(1e-300,np.max(abs(density)))
 cover_err=np.max(abs(covered-native_cover)/native_cover)
 assert max(load_err,cell_err,cover_err)<1e-8,(cid,load_err,cell_err,cover_err)
 total=np.sum(q*np.prod(hi-lo,axis=1))*L**3
 assert abs(total-float(r['source_W']))<1e-10*total
 assert abs(total-float(r['wall_W']))<1e-7*total
 K=coo_matrix((valK,(rowsK,colsK)),shape=(len(xyz),len(xyz))).tocsr()
 fixed=(xyz[:,2]==0)|(xyz[:,2]==L);free=~fixed
 T=np.full(len(P),300.);T[free]+=spsolve(K[free][:,free],loads[free])
 natT=np.array([float(v['T_K']) for v in nod[cid]])
 terr=np.max(abs(T-natT));assert terr<1e-6,(cid,terr)
 exact_err=None;exact_max=None;opt_err=None;opt_source_err=None
 if kind in (1,2):
  z=xyz[:,2];sl=lo[::9,2]*L;sh=hi[::9,2]*L;qq=q[::9]
  J=np.sum(qq*((L-sl)**2-(L-sh)**2))/(2*L)
  exact=300+J*z/1.7-((np.maximum(0,z[:,None]-sl)**2-np.maximum(0,z[:,None]-sh)**2)@qq)/(2*1.7)
  exact_err=np.sqrt(np.mean((exact-natT)**2));exact_max=np.max(abs(exact-natT))
 if kind==2:
  op=optic[cid];zl=np.array([float(v['lo_m']) for v in op]);zh=np.array([float(v['hi_m']) for v in op]);a=np.array([float(v['absorptance']) for v in op])
  epsilon=[complex(float(v['eps_real']),float(v['eps_imag'])) for v in op]
  mat=np.eye(2,dtype=complex);k0=2*np.pi/650e-9
  for er,dz in zip(epsilon,zh-zl):
   nn=cmath.sqrt(er);theta=k0*nn*dz
   mat=np.array([[cmath.cos(theta),1j*cmath.sin(theta)/nn],[1j*nn*cmath.sin(theta),cmath.cos(theta)]])@mat
  u=mat@np.array([1.,1.]);v=mat@np.array([1.,-1.]);rr=(1.35*u[0]-u[1])/(v[1]-1.35*v[0]);tt=u[0]+rr*v[0]
  exactA=1-abs(rr)**2-1.35*abs(tt)**2;opt_err=abs(exactA-sum(a))
  srcq=[2e8*np.sum(a*np.maximum(0,np.minimum(h,zh)-np.maximum(l,zl))/(zh-zl))/(h-l) for l,h in zip(lo[:,2]*L,hi[:,2]*L)]
  opt_source_err=np.max(abs(q-srcq))/max(q)
  assert opt_err<.01 and opt_source_err<1e-12
 rows.append(dict(case=cid,N=N,kind=kind,skew=r['skew'],load_relative=load_err,cell_relative=cell_err,coverage_relative=cover_err,independent_T_max=terr,analytic_T_rms=exact_err,analytic_T_max=exact_max,optical_A_error=opt_err,optical_source_relative=opt_source_err))
 counts['nodes']+=len(xyz);counts['tets']+=len(ids)
 print('done',cid,'N',N,'kind',kind,'load',load_err,'T',terr,flush=True)
with open(out/'reference.csv','w') as f:
 w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
print('independent cases',len(rows),'counts',dict(counts))
for k in ('load_relative','cell_relative','coverage_relative','independent_T_max'):print(k,max(r[k] for r in rows))
for kind in (1,2):
 for N in (2,4,8):
  rr=[r for r in rows if r['kind']==kind and r['N']==N]
  print('continuum',kind,N,'max RMS',max(r['analytic_T_rms'] for r in rr),'max node',max(r['analytic_T_max'] for r in rr))
print('optical independent A max error',max(r['optical_A_error'] for r in rows if r['kind']==2),'source relative',max(r['optical_source_relative'] for r in rows if r['kind']==2))
