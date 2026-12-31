import os
for key in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS"):os.environ[key]="1"
import csv,sys,collections,math
import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import spsolve
from numpy.polynomial.legendre import leggauss
data=collections.defaultdict(lambda:collections.defaultdict(list))
for a in csv.reader(open(sys.argv[1])):data[int(a[1])][a[0]].append(a)
dpoly=np.array([4.25,-12.5,12,-4]);qpoly=np.polynomial.polynomial.polymul(dpoly,dpoly);qpoly[0]+=4;qpoly[4]+=400
V=lambda x:x*(4.25+x*(-6.25+x*(4-x)))
T=lambda x:300+sum(c*(x-x**(i+2))/((i+1)*(i+2)) for i,c in enumerate(qpoly))
exact_joule=sum(c/(i+1) for i,c in enumerate(np.polynomial.polynomial.polymul(dpoly,dpoly)))
def quad(n):
 x,w=leggauss(n);x=(x+1)/2;w=w/2
 Q=[];W=[]
 for i,a in enumerate(x):
  for j,b in enumerate(x):
   for k,c in enumerate(x):Q.append([(1-a)*(1-b)*(1-c),a,(1-a)*b,(1-a)*(1-b)*c]);W.append(w[i]*w[j]*w[k]*(1-a)**2*(1-b))
 return np.array(Q),np.array(W)
Q,W=quad(5)
# Independent exact positive degree-two tetrahedral moments via four
# permutations of explicit analytic a,b. Same stated discretization, not
# same assembly implementation (inverse shape interpolation matrices).
a=(5+3*np.sqrt(5))/20;b=(5-np.sqrt(5))/20
Q2=np.full((4,4),b);np.fill_diagonal(Q2,a);W2=np.full(4,1/24.)
rows=[];state={};mxV=mxT=mxJ=mxBal=maxTransfer=0;solves=0
for i,g in data.items():
 r=g['R'][0];nn,ne=int(r[6]),int(r[7]);qualified=int(r[8]);stop=int(r[9]);target_e,target_t=map(float,r[10:12])
 xy=np.array([[float(a[k]) for k in [3,4,5]] for a in g['N']]);v=np.array([float(a[6]) for a in g['N']]);temp=np.array([float(a[7]) for a in g['N']])
 t=np.array([[int(a[k]) for k in [3,4,5,6]] for a in g['T']]);J=np.array([float(a[7]) for a in g['T']]);cell_e=np.array([float(a[8]) for a in g['T']]);base_t=np.array([float(a[9]) for a in g['T']]);heated=np.array([float(a[10]) for a in g['T']])
 assert len(xy)==nn and len(t)==ne and np.all(cell_e==.5) and np.all(base_t==4)
 assert np.max(abs(heated-base_t-J))<1e-10
 face=collections.Counter(tuple(sorted(tt[j] for j in range(4) if j!=omit)) for tt in t for omit in range(4));assert max(face.values())<=2
 boundary=np.array(sorted(set(j for f,c in face.items() if c==1 for j in f)));free=np.setdiff1d(np.arange(nn),boundary)
 assert max(abs(v[boundary]-V(xy[boundary,0])),default=0)<1e-10
 assert max(abs(temp[boundary]-T(xy[boundary,0])),default=0)<1e-10
 coords=xy[t];D=np.concatenate([np.ones((ne,4,1)),coords-coords[:,0:1,:]],axis=2);det=np.abs(np.linalg.det(D));vol=det/6
 grad=np.linalg.inv(D)[:,1:,:].transpose(0,2,1)
 localK=vol[:,None,None]*np.einsum('eid,ejd->eij',grad,grad)
 ii=np.broadcast_to(t[:,:,None],(ne,4,4)).ravel();jj=np.broadcast_to(t[:,None,:],(ne,4,4)).ravel()
 K=sp.coo_matrix((localK.ravel(),(ii,jj)),shape=(nn,nn)).tocsr()
 xq=np.einsum('qa,ead->eqd',Q2,coords)[:,:,0]
 def load(f):
  elem=det[:,None]*np.einsum('q,eq,qa->ea',W2,f,Q2);out=np.zeros(nn);np.add.at(out,t.ravel(),elem.ravel());return out
 def solve(b,bc):
  z=np.zeros(nn);z[boundary]=bc(xy[boundary,0]);z[free]=spsolve(K[free][:,free],b[free]-(K[free][:,boundary]@z[boundary]));return z
 fe=load(12*(1-xq)**2+cell_e[:,None]);rv=solve(fe,V)
 gradV=np.einsum('ea,ead->ed',rv[t],grad);jjoule=np.einsum('ed,ed->e',gradV,gradV)
 ft=load(400*xq**4+base_t[:,None]+jjoule[:,None]);rt=solve(ft,T)
 ev=float(np.max(abs(v-rv)));et=float(np.max(abs(temp-rt)));ej=float(np.max(abs(J-jjoule)))
 mxV=max(mxV,ev);mxT=max(mxT,et);mxJ=max(mxJ,ej)
 assert ev<1e-8 and et<1e-7 and ej<1e-6,(i,ev,et,ej)
 power=float(np.sum(jjoule*vol));gen=float(np.sum(ft))
 assert abs(power-float(r[12]))<1e-7 and abs(gen-float(r[13]))<1e-7
 residual_e=K@v-fe;residual_t=K@temp-ft
 bal=max(abs(np.sum(fe)+np.sum(residual_e[boundary])),abs(gen+np.sum(residual_t[boundary])))
 mxBal=max(mxBal,bal);assert bal<1e-7
 x=np.einsum('qa,ead->eqd',Q,coords)[:,:,0];u=np.einsum('qa,ea->eq',Q,v[t]);h=np.einsum('qa,ea->eq',Q,temp[t])
 ve=float(np.sqrt(np.sum(det[:,None]*W[None,:]*(u-V(x))**2)))
 te=float(np.sqrt(np.sum(det[:,None]*W[None,:]*(h-T(x))**2)))
 # Native history: independently check each union/ratio/budget gate.
 cycles=g['C']
 for c in cycles:
  e,t_=float(c[5]),float(c[6]);er,tr=map(float,c[7:9]);em,tm,union=map(int,c[9:12]);ef,tf=map(float,c[12:14]);ref=bool(int(c[16]))
  assert abs(er-e/target_e)<1e-10*max(1,abs(er)) and abs(tr-t_/target_t)<1e-10*max(1,abs(tr))
  assert max(em,tm)<=union<=em+tm
  if em:assert ef>=.5-1e-12 and e>target_e
  if tm:assert tf>=.5-1e-12 and t_>target_t
  if ref:assert max(map(float,c[17:21]))<1e-12
 assert qualified==(float(cycles[-1][5])<=target_e and float(cycles[-1][6])<=target_t)
 if stop==2:assert int(cycles[-1][15])>int(r[5]) and not int(cycles[-1][16])
 state[i]=(xy,t,v,temp,vol,J,np.array([[float(a[3]),float(a[4])] for a in g["H"]]))
 # Parent/child direct geometry and interpolation audit on deterministic
 # joint chain: previous complete run is the prior accepted mesh.
 if i in (1,2,3):
  old=state[i-1];aa=g['A'][0];cn,ct=map(int,aa[2:4]);assert cn==len(old[0]) and ct==len(old[1])
  par=np.array([int(a[3]) for a in g['P']]);mid=np.array([[int(a[3]),int(a[4])] for a in g['E']]);fld=np.array([[float(a[3]),float(a[4])] for a in g['F']])
  assert np.array_equal(xy[:cn],old[0])
  assert np.max(abs(xy[cn:]-(old[0][mid[:,0]]+old[0][mid[:,1]])/2))<1e-14
  assert np.max(abs(fld[:cn,0]-old[2]))<1e-12 and np.max(abs(fld[:cn,1]-old[3]))<1e-10
  assert np.max(abs(fld[cn:,0]-(old[2][mid[:,0]]+old[2][mid[:,1]])/2))<1e-12
  assert np.max(abs(fld[cn:,1]-(old[3][mid[:,0]]+old[3][mid[:,1]])/2))<1e-10
  summed=np.bincount(par,weights=vol,minlength=ct);vd=float(np.max(abs(summed-old[4])/old[4]));maxTransfer=max(maxTransfer,vd);assert vd<1e-12
  assert abs(np.sum(old[5][par]*vol)-np.sum(old[5]*old[4]))<1e-12
  # Reconstruct both independent Dörfler prefixes from prior element
  # diagnostics, then union: no unit-mixed sum or dropped failing field.
  def mark(col,target):
   eta=old[6][:,col];total=np.linalg.norm(eta)
   if total<=target:return set()
   order=sorted(range(ct),key=lambda k:(-eta[k],k));ss=0.;marked=[]
   for k in order:
    marked.append(k);ss+=eta[k]**2
    if ss>=.5*total**2*(1-1e-14):break
   return set(marked)
  marks=mark(0,target_e)|mark(1,target_t)
  actual=set(int(a[2]) for a in g['M']);assert marks==actual
  # Independent explicit edge bisection topology, with symbolic midpoint ids,
  # verifies closure child counts rather than reusing native table.
  import itertools
  split=sorted(set(tuple(sorted((old[1][k][a],old[1][k][b]))) for k in marks for a,b in itertools.combinations(range(4),2)))
  assert len(split)==len(mid) and set(split)==set(map(tuple,mid))
  mids={e:cn+j for j,e in enumerate(split)}
  assert len(xy)==cn+len(split)
  counts=[]
  for tet in old[1]:
   kids=[set(tet)]
   for edge in sorted(tuple(sorted(e)) for e in itertools.combinations(tet,2)):
    if edge not in mids:continue
    a,b=edge;new=[]
    for child in kids:
     if a in child and b in child:new.extend([(child-{a})|{mids[edge]},(child-{b})|{mids[edge]}])
     else:new.append(child)
    kids=new
   counts.append(len(kids))
  assert np.array_equal(np.array(counts),np.bincount(par,minlength=ct))
 rows.append([i,int(r[3]),nn,ne,qualified,stop,ve,te,power,abs(power-exact_joule),ev,et,ej,bal,float(cycles[-1][5]),float(cycles[-1][6])]);solves+=2
with open(sys.argv[2],'w') as f:csv.writer(f).writerows(rows)
print(f'cases={len(rows)} independent sparse solves={solves} maxV={mxV:.6g} maxT={mxT:.6g} maxJoule={mxJ:.6g} maxBalance={mxBal:.6g} maxParentVolumeRel={maxTransfer:.6g}')
for a in rows:print('case',a[0],'cells',a[3],'V/T L2',a[6],a[7],'Joule',a[8],'stop',a[5])
assert len(rows)==11 and rows[3][6]<rows[0][6] and rows[3][7]<rows[0][7] and rows[6][4]==1 and rows[7][5]==2
