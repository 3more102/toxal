import os,sys,csv,collections
for k in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS"):os.environ[k]="1"
from pathlib import Path
import numpy as np
from scipy.linalg import eigh
p=Path(sys.argv[1]);out=Path(sys.argv[2]);out.mkdir(exist_ok=True,parents=True)
def tab(n):return list(csv.DictReader(open(p/n)))
def group(n):
 d=collections.defaultdict(list)
 for r in tab(n):d[int(r['case'])].append(r)
 return d
nodes=group('nodes.csv');cells=group('cells.csv');modes=group('eigenvalues.csv');projs=group('projectors.csv');fields=group('fields.csv')
results=[];fdrows=[];stats=collections.defaultdict(float);counts=collections.Counter();rotmax=0.
for r in tab('summary.csv'):
 c,f,N,sel,status=(int(r[k])for k in ('case','family','N','selected','status'))
 ns=nodes[c];cs=cells[c];xy=np.array([[float(a[k])for k in ('x','y')]for a in ns]);tri=np.array([[int(a[k])for k in ('a','b','c')]for a in cs]);eps=np.array([float(a['eps'])for a in cs]);sl=np.array([float(a['slope'])for a in cs])
 L=max(np.ptp(xy[:,0]),np.ptp(xy[:,1]));coords=xy[tri]/L
 edges=collections.Counter(tuple(sorted((t[i],t[j])))for t in tri for i,j in [(0,1),(1,2),(0,2)])
 boundary={i for e,n in edges.items()if n==1 for i in e};free=np.array([i for i in range(len(xy))if i not in boundary]);assert np.array_equal(free,np.flatnonzero([int(a['free'])for a in ns]))
 n=len(free);idx={v:i for i,v in enumerate(free)};K=np.zeros((n,n));M=np.zeros((n,n));D=np.zeros((n,n))
 for t,q,e,d in zip(tri,coords,eps,sl):
  X=np.column_stack((np.ones(3),q));area=abs(np.linalg.det(X))/2;G=np.linalg.inv(X)[1:,:].T;k=area*(G@G.T);m=area*(np.ones((3,3))+np.eye(3))/12
  for i,u in enumerate(t):
   if u not in idx:continue
   for j,v in enumerate(t):
    if v not in idx:continue
    K[idx[u],idx[v]]+=k[i,j];M[idx[u],idx[v]]+=e*m[i,j];D[idx[u],idx[v]]+=d*m[i,j]
 lam,V=eigh(K,M);native=np.array([float(a['lambda'])for a in modes[c]])
 ev=np.max(abs(native-lam)/lam);stats['eigenvalue_relative']=max(stats['eigenvalue_relative'],ev);assert ev<1e-9,(c,ev)
 first,last=int(r['group_first']),int(r['group_last']);cluster=list(range(first,last+1));rest=[i for i in range(n)if i not in cluster]
 threshold=float(r['threshold']);gaps=np.diff(lam)/lam[1:]
 lo=sel;hi=sel
 while lo>0 and gaps[lo-1]<=threshold:lo-=1
 while hi+1<n and gaps[hi]<=threshold:hi+=1
 assert (first,last)==(lo,hi),(c,first,last,lo,hi)
 assert status==(0 if len(cluster)==1 else 1)
 S=V.T@D@V;U=V[:,cluster];P=U@U.T@M;B=np.zeros((n,n))
 for i in cluster:
  for j in rest:
   cc=lam[i]*S[j,i]/(lam[j]-lam[i]);B[j,i]=cc;B[i,j]=cc+S[i,j]
 dP=V@B@V.T@M;der=-np.mean(lam[cluster]*np.diag(S)[cluster]);cent=np.mean(lam[cluster])
 Pn=np.array([float(a['P'])for a in projs[c]]).reshape(n,n);Dn=np.array([float(a['dP'])for a in projs[c]]).reshape(n,n)
 pe=np.max(abs(P-Pn));de=np.max(abs(dP-Dn));ce=abs(der-float(r['centroid_derivative']))/max(1.,abs(der))
 stats['projector_abs']=max(stats['projector_abs'],pe);stats['projector_derivative_abs']=max(stats['projector_derivative_abs'],de);stats['centroid_derivative_relative_scale']=max(stats['centroid_derivative_relative_scale'],ce)
 assert pe<1e-8 and de<1e-7 and ce<1e-9,(c,pe,de,ce)
 # Independent projector differential identity in the coordinate metric.
 ident=np.linalg.norm(P@dP+dP@P-dP)/max(1.,np.linalg.norm(dP))
 stats['projector_identity_defect']=max(stats['projector_identity_defect'],ident)
 assert ident<1e-8
 uerr=duerr=0.
 if len(cluster)==1:
  i=first;assert c in fields
  un=np.array([float(a['u'])for a in fields[c]])[free];dun=np.array([float(a['du'])for a in fields[c]])[free]
  u=V[:,i];du=V[:,rest]@(lam[i]*S[rest,i]/(lam[rest]-lam[i]))-.5*S[i,i]*u
  if np.dot(u,M@un)<0:u=-u;du=-du
  uerr=np.max(abs(u-un));duerr=np.max(abs(du-dun));stats['field_abs']=max(stats['field_abs'],uerr);stats['field_derivative_abs']=max(stats['field_derivative_abs'],duerr)
  assert uerr<1e-7 and duerr<1e-6,(c,uerr,duerr)
  fd=299792458*der/(4*np.pi*L*np.sqrt(lam[i]));assert abs(float(r['frequency_derivative'])-fd)/max(abs(fd),1)<1e-9
 else:assert c not in fields and float(r['lambda_derivative'])==0
 # Independent central finite differences of actual recomputed full eigenspaces.
 for h in [1e-2,5e-3,2.5e-3,1e-3]:
  Ml=M-h*D;Mr=M+h*D;ll,Vl=eigh(K,Ml);lr,Vr=eigh(K,Mr)
  Pl=Vl[:,cluster]@Vl[:,cluster].T@Ml;Pr=Vr[:,cluster]@Vr[:,cluster].T@Mr
  pfd=(Pr-Pl)/(2*h);dfd=np.mean(lr[cluster]-ll[cluster])/(2*h)
  ep=np.linalg.norm(pfd-dP);ec=abs(dfd-der)
  fdrows.append([c,h,ep,ec])
  if h==1e-3:
   assert ep<max(1e-7,1e-4*np.linalg.norm(dP)) and ec<max(1e-5,1e-4*abs(der)),(c,ep,ec)
 # Exact repeated-pair basis rotation control: rotate M-normalized basis
 # within cluster; use same degenerate eigenvalue to avoid basis assignment.
 if f==3:
  assert last-first==1 and abs(lam[first]-lam[last])/lam[first]<1e-9
  Q=np.eye(n);ang=.731;Q[first:first+2,first:first+2]=[[np.cos(ang),-np.sin(ang)],[np.sin(ang),np.cos(ang)]]
  V2=V@Q;S2=V2.T@D@V2;B2=np.zeros((n,n));l0=np.mean(lam[cluster])
  for i in cluster:
   for j in rest:
    cc=l0*S2[j,i]/(lam[j]-l0);B2[j,i]=cc;B2[i,j]=cc+S2[i,j]
  d2=V2@B2@V2.T@M;rot=np.max(abs(d2-dP));rotmax=max(rotmax,rot);assert rot<1e-8
 if f==0:
  assert abs(der/cent+.2)<1e-10 and np.max(abs(dP))<1e-10
 counts[(f,status)]+=1;results.append([c,f,N,float(r['param']),status,n,first,last,cent,der,ev,pe,de,ce,uerr,duerr,ident,np.linalg.norm(dP)])
with open(out/'reference.csv','w')as f:
 w=csv.writer(f);w.writerow(['case','family','N','parameter','status','free','cluster_first','cluster_last','centroid','centroid_derivative','eigenvalue_rel','projector_abs','projector_derivative_abs','centroid_derivative_rel_scale','field_abs','field_derivative_abs','projector_identity_defect','projector_derivative_norm']);w.writerows(results)
with open(out/'finite_difference.csv','w')as f:
 w=csv.writer(f);w.writerow(['case','h','projector_derivative_FD_error','centroid_derivative_FD_error']);w.writerows(fdrows)
print('cases',len(results),'status',counts,'max independent comparisons',dict(stats),'repeated-cluster rotated basis derivative max change',rotmax)
