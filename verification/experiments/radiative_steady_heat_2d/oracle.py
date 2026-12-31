import csv,sys,os,collections
for k in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):os.environ[k]='1'
from pathlib import Path
import numpy as np
from scipy.sparse import coo_matrix,diags
from scipy.sparse.linalg import spsolve
from scipy.optimize import brentq
import mpmath as mp
SIG=5.670374419e-8
p=Path(sys.argv[1]);out=Path(sys.argv[2]);out.mkdir(exist_ok=True,parents=True)
def tab(n):return list(csv.DictReader(open(p/n)))
def group(n):
 d=collections.defaultdict(list)
 for r in tab(n):d[int(r['case'])].append(r)
 return d
cells=group('cells.csv');boundaries=group('boundaries.csv');faces=group('faces.csv');flux=group('flux.csv');hist=group('history.csv')
def face(T,G,A,h,eps,ta,tr):
 q=lambda t:A*(h*(t-ta)+eps*SIG*(t-tr)*(t+tr)*(t*t+tr*tr))
 lo,hi=min(T,ta,tr),max(T,ta,tr)
 s=lo if lo==hi else brentq(lambda x:G*(x-T)+q(x),lo,hi,xtol=1e-12,rtol=1e-14)
 H=A*(h+4*eps*SIG*s**3)
 return s,q(s),G*H/(G+H)
reference=[];analytic=[];maxfield=maxsurface=maxflux=maxtangent=maxfd=maxbalance=0.;nf=0
for r in tab('summary.csv'):
 cid,kind,nx,ny=(int(r[k])for k in ('case','kind','nx','ny'))
 W,H,D=(float(r[k])for k in ('width','height','depth'));dx=W/nx;dy=H/ny;n=nx*ny
 k,source,initial,native=(np.array([float(a[name])for a in cells[cid]])for name in ('k','source','initial','T'))
 vol=dx*dy*D;Ax=dy*D;Ay=dx*D;rows=[];cols=[];values=[];b=source*vol
 diag=np.zeros(n);interior=[];edge=[]
 for j in range(ny):
  for i in range(nx):
   c=i+nx*j
   if i+1<nx:interior.append((0,i+1+(nx+1)*j,c,c+1,Ax/(dx/(2*k[c])+dx/(2*k[c+1]))))
   if j+1<ny:interior.append((1,i+nx*(j+1),c,c+nx,Ay/(dy/(2*k[c])+dy/(2*k[c+nx]))))
 for axis,idx,c,z,g in interior:
  diag[c]+=g;diag[z]+=g;rows.extend([c,z]);cols.extend([z,c]);values.extend([-g,-g])
 nl=[]
 for a in boundaries[cid]:
  side,typ=int(a['side']),int(a['type']);v,h,eps,ta,tr=(float(a[name])for name in ('value','film','eps','air','rad'))
  for j in range(ny if side<2 else nx):
   if side==0:c,idx,area,half,axis,sign=nx*j,(nx+1)*j,Ax,dx/2,0,-1
   elif side==1:c,idx,area,half,axis,sign=nx-1+nx*j,nx+(nx+1)*j,Ax,dx/2,0,1
   elif side==2:c,idx,area,half,axis,sign=j,j,Ay,dy/2,1,-1
   else:c,idx,area,half,axis,sign=j+nx*(ny-1),j+nx*ny,Ay,dy/2,1,1
   G=area*k[c]/half
   if typ==3:
    nl.append((side,j,c,axis,idx,sign,G,area,h,eps,ta,tr))
   elif typ==0:b[c]-=area*v;edge.append((axis,idx,c,sign,0.,area*v))
   else:
    g=G if typ==1 else area/(half/k[c]+1/h)
    diag[c]+=g;b[c]+=g*v;edge.append((axis,idx,c,sign,g,-g*v))
 A=coo_matrix((values+list(diag),(rows+list(range(n)),cols+list(range(n)))),shape=(n,n)).tocsr()
 def evaluate(T):
  residual=A@T-b;der=np.zeros(n);F=[np.zeros((nx+1)*ny),np.zeros(nx*(ny+1))]
  for axis,idx,c,z,g in interior:F[axis][idx]=g*(T[c]-T[z])
  for axis,idx,c,sign,g,v in edge:F[axis][idx]=sign*(g*T[c]+v)
  for side,j,c,axis,idx,sign,G,area,h,eps,ta,tr in nl:
   s,q,d=face(T[c],G,area,h,eps,ta,tr);residual[c]+=q;der[c]+=d;F[axis][idx]=sign*q
  return residual,der,F
 T=initial.copy()
 for it in range(100):
  res,dd,F=evaluate(T)
  if np.linalg.norm(res,np.inf)<1e-11:break
  inc=spsolve(A+diags(dd),-res);alpha=1.
  while alpha>2**-30:
   trial=T+alpha*inc
   if np.all(trial>0) and np.linalg.norm(evaluate(trial)[0])<np.linalg.norm(res):T=trial;break
   alpha*=.5
  else:raise AssertionError(('independent Newton line search failed',cid))
 else:raise AssertionError(('independent Newton exhausted',cid))
 err=np.max(abs(T-native));maxfield=max(maxfield,err);assert err<2e-5,(cid,err)
 RN,_,FN=evaluate(native)
 assert np.max(abs(RN))<float(r['max_cell'])+2e-10
 nxface=FN[0].reshape(ny,nx+1);nyface=FN[1].reshape(ny+1,nx)
 outward=nxface[:,-1].sum()-nxface[:,0].sum()+nyface[-1,:].sum()-nyface[0,:].sum()
 bal=abs(np.sum(source*vol)-outward-float(r['balance']));maxbalance=max(maxbalance,bal);assert bal<2e-9
 for a in flux[cid]:
  q=FN[int(a['axis'])][int(a['index'])];e=abs(q-float(a['heat']));maxflux=max(maxflux,e);assert e<2e-9
 assert len(nl)==len(faces[cid])
 for a,f in zip(faces[cid],nl):
  side,j,c,ax,idx,sign,G,area,h,eps,ta,tr=f;assert (int(a['side']),int(a['index']),int(a['cell']))==(side,j,c)
  tc=native[c];s,q,d=face(tc,G,area,h,eps,ta,tr);serr=abs(float(a['Tsurface'])-s);maxsurface=max(maxsurface,serr)
  assert serr<1e-7
  te=abs(float(a['tangent'])/d-1);maxtangent=max(maxtangent,te);assert te<1e-8
  fd=(face(tc+1e-3,G,area,h,eps,ta,tr)[1]-face(tc-1e-3,G,area,h,eps,ta,tr)[1])/.002
  fderr=abs(fd/d-1);maxfd=max(maxfd,fderr);assert fderr<1e-6
  qv=area*h*(float(a['Tsurface'])-ta);qr=area*eps*SIG*(float(a['Tsurface'])-tr)*(float(a['Tsurface'])+tr)*(float(a['Tsurface'])**2+tr**2)
  assert abs(qv-float(a['qconv']))<1e-10 and abs(qr-float(a['qrad']))<1e-10
  assert abs(G*(tc-float(a['Tsurface']))-qv-qr-float(a['defect']))<1e-10
  nf+=1
 hh=hist[cid];assert len(hh)==int(r['steps'])+1 and all(float(a['norm'])>float(b['norm'])for a,b in zip(hh,hh[1:]))
 assert float(hh[-1]['max'])<=float(hh[-1]['limit'])
 reference.append([cid,kind,nx,ny,err,np.max(abs(RN)),outward,bal,len(hh)-1,it])
 if kind<6:
  mp.mp.dps=60;left=mp.mpf(str(float(boundaries[cid][0]['value'])));h,eps,ta,tr=[mp.mpf(str(float(boundaries[cid][1][name]))) for name in ('film','eps','air','rad')]
  sigma=mp.mpf('5.670374419e-8');R=sum(mp.mpf(str(dx))/mp.mpf(str(x))for x in k[:nx]);Q=mp.mpf(str(source[0]));L=mp.mpf(str(W))
  fluxenv=lambda s:h*(s-ta)+eps*sigma*(s**4-tr**4)
  # Zero source: exact series-resistance solution, piecewise-linear in x.
  # Uniform source: exact continuous analytic slab, quadratic in x.
  eq=lambda s:(left-s)/R+Q*L/2-fluxenv(s)
  a=mp.mpf('1');b=mp.mpf('5000')
  for _ in range(220):
   m=(a+b)/2
   if eq(m)>0:a=m
   else:b=m
  surf=(a+b)/2;flux_exact=fluxenv(surf);pred=[]
  if kind!=5:
   R0=mp.mpf('0')
   for ki in k[:nx]:
    dr=mp.mpf(str(dx))/mp.mpf(str(ki));pred.append(float(left-flux_exact*(R0+dr/2)));R0+=dr
  else:
   K=mp.mpf(str(k[0]))
   for i in range(nx):
    x=mp.mpf(str(dx))*(i+mp.mpf('.5'))
    pred.append(float(left+(surf-left+Q*L**2/(2*K))*x/L-Q*x*x/(2*K)))
  ae=np.max(abs(native-np.tile(pred,ny)));se=abs(float(faces[cid][0]['Tsurface'])-float(surf))
  # Independent negative-control model: incorrectly treat the last cell
  # center as a radiative surface (omit its half-cell resistance).
  naive_qerr='n/a';naive_field='n/a'
  if kind!=5:
   Rcenter=R-mp.mpf(str(dx))/(2*mp.mpf(str(k[nx-1])))
   a=mp.mpf('1');b=mp.mpf('5000')
   for _ in range(220):
    m=(a+b)/2
    if (left-m)/Rcenter-fluxenv(m)>0:a=m
    else:b=m
   q_naive=fluxenv((a+b)/2)
   naive_qerr=float(abs(q_naive/flux_exact-1))
   vals=[];rr=mp.mpf('0')
   for ki in k[:nx]:
    dr=mp.mpf(str(dx))/mp.mpf(str(ki));vals.append(float(left-q_naive*(rr+dr/2)));rr+=dr
   naive_field=float(np.max(abs(np.tile(vals,ny)-np.tile(pred,ny))))
  analytic.append([cid,kind,nx,ae,se,float(surf),float(flux_exact),naive_qerr,naive_field])
  if kind!=5:assert ae<2e-5 and se<2e-5
assert len(reference)==23
bad=tab('failures.csv');assert len(bad)==4 and all(int(r['status'])!=0 and int(r['field_size'])==0 and int(r['face_size'])==0 for r in bad)
assert int(bad[0]['status'])==1 and int(bad[1]['status'])==4 and int(bad[3]['status'])==4
for name,head,data in [('reference.csv',['case','kind','nx','ny','max_field_diff_K','max_residual_W','reference_outward_W','balance_difference_W','native_steps','reference_steps'],reference),('analytic.csv',['case','kind','nx','max_field_error_K','surface_error_K','analytic_surface_K','analytic_flux_W_m2','naive_center_flux_relative_error','naive_center_max_cell_error_K'],analytic)]:
 with open(out/name,'w')as f:w=csv.writer(f);w.writerow(head);w.writerows(data)
heat=[r for r in analytic if r[1]==5];assert heat[-1][3]<heat[0][3]/20 and max(r[4]for r in heat)<2e-8
print('cases',len(reference),'independent nonlinear sparse solves',len(reference),'high-precision slab references',len(analytic),'face derivative/closure references',nf,'max field/surface/flux/tangent/FD/balance differences',maxfield,maxsurface,maxflux,maxtangent,maxfd,maxbalance)
