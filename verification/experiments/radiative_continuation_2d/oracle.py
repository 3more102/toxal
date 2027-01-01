import csv,sys,os,collections
for k in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):os.environ[k]='1'
from pathlib import Path
import numpy as np
from scipy.sparse import coo_matrix,diags
from scipy.sparse.linalg import spsolve
from scipy.optimize import brentq
SIG=5.670374419e-8
p=Path(sys.argv[1]);out=Path(sys.argv[2]);out.mkdir(exist_ok=True,parents=True)
def tab(n):return list(csv.DictReader(open(p/n)))
def group(n,*keys):
 d=collections.defaultdict(list)
 for r in tab(n):d[tuple(int(r[k])for k in keys)].append(r)
 return d
cells=group('cells.csv','case');boundaries=group('boundaries.csv','case');attempts=group('attempts.csv','case');accepted=group('accepted.csv','case');fields=group('fields.csv','case','accepted')
def blend(a,b,t):return a if t==0 else b if t==1 else (1-t)*a+t*b
def face(T,G,A,h,e,ta,tr):
 q=lambda t:A*(h*(t-ta)+e*SIG*(t-tr)*(t+tr)*(t*t+tr*tr))
 lo,hi=min(T,ta,tr),max(T,ta,tr)
 s=lo if lo==hi else brentq(lambda x:G*(x-T)+q(x),lo,hi,xtol=1e-12,rtol=1e-14)
 hh=A*(h+4*e*SIG*s**3)
 return q(s),G*hh/(G+hh)
def setup(s):
 cid=int(s['case']);nx,ny=int(s['nx']),int(s['ny']);dx=float(s['width'])/nx;dy=float(s['height'])/ny;D=float(s['depth']);vol=dx*dy*D;n=nx*ny
 k,src0,src1=(np.array([float(a[name])for a in cells[cid,]])for name in ('k','source_start','source_target'))
 rows=[];cols=[];values=[];diag=np.zeros(n);linear=[];nl=[]
 for j in range(ny):
  for i in range(nx):
   c=i+nx*j
   for z,half,area in (((c+1,dx/2,dy*D),) if i+1<nx else ()) + (((c+nx,dy/2,dx*D),) if j+1<ny else ()):
    g=area/(half/k[c]+half/k[z]);diag[c]+=g;diag[z]+=g;rows.extend([c,z]);cols.extend([z,c]);values.extend([-g,-g])
 for a in boundaries[cid,]:
  side,typ=int(a['side']),int(a['type']);isnl=int(a['nonlinear'])
  for j in range(ny if side<2 else nx):
   if side==0:c,area,half=nx*j,dy*D,dx/2
   elif side==1:c,area,half=nx-1+nx*j,dy*D,dx/2
   elif side==2:c,area,half=j,dx*D,dy/2
   else:c,area,half=j+nx*(ny-1),dx*D,dy/2
   G=area*k[c]/half
   if isnl:nl.append((c,G,area,*[float(a[name])for name in ('h0','h1','e0','e1','ta0','ta1','tr0','tr1')]))
   else:
    g=0 if typ==0 else G if typ==1 else area/(half/k[c]+1/float(a['film']))
    diag[c]+=g
    linear.append((c,g,area,float(a['linear_start']),float(a['linear_target'])))
 A=coo_matrix((values+list(diag),(rows+list(range(n)),cols+list(range(n)))),shape=(n,n)).tocsr()
 def system(t):
  source=blend(src0,src1,t)*vol;b=source.copy();ns=[]
  for c,g,area,v0,v1 in linear:
   v=blend(v0,v1,t);b[c]+=g*v if g else -area*v
  for c,G,area,h0,h1,e0,e1,ta0,ta1,tr0,tr1 in nl:
   ns.append((c,G,area,blend(h0,h1,t),blend(e0,e1,t),blend(ta0,ta1,t),blend(tr0,tr1,t)))
  def evaluate(T):
   res=A@T-b;d=np.zeros(n)
   for c,G,area,h,e,ta,tr in ns:
    q,g=face(T[c],G,area,h,e,ta,tr);res[c]+=q;d[c]+=g
   return res,d
  return source,evaluate
 return n,A,system
def solve(n,A,ev,initial):
 T=initial.copy()
 for _ in range(100):
  r,d=ev(T)
  if np.max(abs(r))<1e-12:return T
  inc=spsolve(A+diags(d),-r);alpha=1.
  while alpha>2**-30:
   trial=T+alpha*inc
   if np.all(trial>0) and np.linalg.norm(ev(trial)[0])<np.linalg.norm(r):T=trial;break
   alpha*=.5
  else:raise AssertionError('independent continuation reference line search failed')
  # evaluating exact same root is unnecessary here; all points solved afresh
 raise AssertionError('independent continuation reference exhausted')
metrics=[];outcomes=[];maxerr=maxres=maxbalance=maxdef=0.;ref_count=0;pred_count=0;fallback_count=0;range_count=0;rejected_count=0
for s in tab('summary.csv'):
 cid=int(s['case']);route=int(s['route']);n,A,system=setup(s)
 ac=accepted[cid,];att=attempts[cid,];assert len(ac)==int(s['accepted']) and len(att)==int(s['attempts'])
 current=-1.;previous_lambda=-1.;last_native=np.full(n,300.);previous_native=None;last_reference=last_native.copy();iacc=0
 for j,a in enumerate(att):
  lam=float(a['lambda']);step=float(a['step']);pred=int(a['predictor']);dec=int(a['decision']);status=int(a['solver_status'])
  assert int(a['attempt'])==j
  if j==0:assert lam==0 and step==0 and pred==0
  else:
   assert lam>current and abs(lam-current-step)<1e-15
   if pred==3:
    assert j>0 and int(att[j-1]['predictor'])==2 and int(att[j-1]['decision'])==1 and float(att[j-1]['lambda'])==lam
    fallback_count+=1
  guess=last_native.copy()
  if pred==2 or int(a['range_fallback']):
   assert previous_native is not None and current>previous_lambda
   g=last_native.astype(np.longdouble)+np.longdouble(step)/np.longdouble(current-previous_lambda)*(last_native.astype(np.longdouble)-previous_native)
   if int(a['range_fallback']):
    assert np.any(g<float(s['min_temp'])) or np.any(g>float(s['max_temp']));range_count+=1
   else:guess=np.asarray(g,float)
  if dec==1:
   assert status!=0;continue
  assert status==0
  if dec==2:
   assert float(a['defect'])>float(a['limit']);rejected_count+=1
   _,ev=system(lam);T=solve(n,A,ev,last_reference);ref_count+=1
   dd=abs(float(a['defect'])-np.max(abs(T-guess)));maxdef=max(maxdef,dd);assert dd<2e-5,(cid,j,dd)
   continue
  # A rejected attempt has not modified current/previous accepted state.
  arow=ac[iacc];assert float(arow['lambda'])==lam and int(arow['accepted'])==iacc
  native=np.array([float(x['T'])for x in fields[cid,iacc]])
  assert len(native)==n and np.min(native)>=float(s['min_temp']) and np.max(native)<=float(s['max_temp'])
  source,ev=system(lam);T=solve(n,A,ev,last_reference);ref_count+=1
  err=float(np.max(abs(T-native)));maxerr=max(maxerr,err);assert err<2e-5,(cid,iacc,err)
  rr,_=ev(native);rn=float(np.max(abs(rr)));recordres=float(arow['max_cell'])
  assert recordres<=float(arow['cell_limit']) and rn<=recordres+2e-9
  maxres=max(maxres,abs(rn-recordres))
  generated=float(source.sum());outward=generated+float(rr.sum());recordbal=float(arow['balance'])
  balanceerr=abs(generated-outward-recordbal);maxbalance=max(maxbalance,balanceerr)
  assert abs(generated-float(arow['generated']))<2e-10 and balanceerr<2e-8
  if j:
   defect=float(np.max(abs(native-guess)));pred_count+=1
   assert abs(defect-float(a['defect']))<1e-10
   assert float(a['defect'])<=float(a['limit'])
  metrics.append([cid,iacc,lam,err,rn,recordres,balanceerr,float(np.max(native))])
  previous_lambda=current;previous_native=last_native;current=lam;last_native=native;last_reference=T;iacc+=1
 assert iacc==len(ac) and current==float(s['last_lambda'])
 assert (int(s['continuation_status'])==0)==(current==1.)
 if route==3:
  # Unconstrained positive-temperature mathematical reference for exact
  # target intentionally beyond the declared continuation temperature window.
  _,ev=system(1.);unbounded=solve(n,A,ev,last_reference);ref_count+=1
  assert current<1 and np.max(unbounded)>float(s['max_temp'])
  outcomes.append([cid,route,current,float(np.max(last_native)),float(np.max(unbounded))])
 else:outcomes.append([cid,route,current,float(np.max(last_native)),float(np.max(last_reference))])
assert len(outcomes)==16 and len(metrics)==sum(int(a['accepted']) for a in tab('summary.csv'))
for name,head,data in [('accepted-reference.csv',['case','accepted','lambda','max_field_error_K','reconstructed_cell_residual_W','reported_cell_residual_W','balance_disagreement_W','max_native_T_K'],metrics),('outcomes.csv',['case','route','last_lambda','last_native_max_K','target_reference_max_K'],outcomes)]:
 with open(out/name,'w')as f:w=csv.writer(f);w.writerow(head);w.writerows(data)
print('trajectories',len(outcomes),'accepted states',len(metrics),'independent sparse reference solves',ref_count,'accepted predictor checks',pred_count,'warm fallbacks',fallback_count,'range fallbacks',range_count,'converged-defect rejects',rejected_count,'max native field/residual/balance/defect differences',maxerr,maxres,maxbalance,maxdef)
