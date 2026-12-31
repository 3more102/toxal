import os,sys,csv,collections,math
for k in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS"):os.environ[k]="1"
from pathlib import Path
import numpy as np
import mpmath as mp
from scipy.optimize import least_squares
from scipy.linalg import svdvals
mp.mp.dps=80
p=Path(sys.argv[1]);out=Path(sys.argv[2]);out.mkdir(exist_ok=True,parents=True)
def tab(n):return list(csv.DictReader(open(p/n)))
def group(n,*keys):
 d=collections.defaultdict(list)
 for r in tab(n):d[tuple(int(r[k])for k in keys)].append(r)
 return d
params=group('params.csv','case');samples=group('samples.csv','case','split');trace=group('trace.csv','case');tp=group('trace_params.csv','case','trial');sing=group('singular.csv','case');der=group('derivatives.csv','case','i')
def freq_mask(L,D):return np.array([False]+[x for _ in range(L)for x in [False,True,True]]+[x for _ in range(D)for x in [False,True]],bool)
def eval(z,w,L,D):
 p=np.exp(z);w=np.asarray(w);v=np.full(w.shape,p[0],complex);cols=[np.full(w.shape,p[0],complex)];k=1
 for i in range(L):
  a,r,g=p[k:k+3];den=r*r-w*w-1j*g*w;q=a*r*r/den;v+=q;cols.extend([q,2*q*(1-r*r/den),q*1j*g*w/den]);k+=3
 for i in range(D):
  a,b=p[k:k+2];den=b-1j*w;rad=b/den;q=a*rad;v+=q;cols.extend([q,q*(1-rad)]);k+=2
 return v,np.stack(cols,axis=1)
stats=collections.defaultdict(float);rows=[];trace_count=0;mp_count=0;statuses=collections.Counter()
for r in tab('summary.csv'):
 c,v,L,D=(int(r[k])for k in ('case','variant','L','D'));scale=float(r['scale']);mask=freq_mask(L,D);sf=np.where(mask,scale,1.)
 pars={k:np.array([float(a[k])for a in params[(c,)]])/sf for k in ('truth','initial','lower','upper','fitted')}
 z=np.log(pars['fitted']);lo=np.log(pars['lower']);hi=np.log(pars['upper']);z0=np.log(pars['initial'])
 def samp(split):
  rows=samples[(c,split)];w=np.array([float(a['omega'])/scale for a in rows]);y=np.array([complex(float(a['real']),float(a['imag']))for a in rows]);weight=np.array([float(a['weight'])for a in rows]);weight=np.sqrt(weight/weight.sum());native=np.array([complex(float(a['fit_real']),float(a['fit_imag']))for a in rows]);return w,y,weight,native
 w,y,ww,native=samp(0);wh,yh,whh,nh=samp(1)
 assert len(set(w)&set(wh))==0
 def fun(z):v,_=eval(z,w,L,D);q=(v-y)*ww;return np.r_[q.real,q.imag]
 def jac(z):_,J=eval(z,w,L,D);J=J*ww[:,None];return np.vstack((J.real,J.imag))
 f=fun(z);J=jac(z);obj=np.dot(f,f)/2;pred,_=eval(z,w,L,D);ph,_=eval(z,wh,L,D);eh=np.linalg.norm((ph-yh)*whh)
 native_err=max(np.max(abs(pred-native)),np.max(abs(ph-nh)));stats['complex_prediction_max']=max(stats['complex_prediction_max'],native_err);assert native_err<1e-11
 stats['objective_max_abs']=max(stats['objective_max_abs'],abs(obj-float(r['objective'])));assert abs(obj-float(r['objective']))<1e-10
 assert abs(eh-float(r['heldout_rms']))<1e-10
 g=J.T@f;pg=np.max(abs(z-np.clip(z-g,lo,hi)));stats['pg_abs']=max(stats['pg_abs'],abs(pg-float(r['grad'])));assert abs(pg-float(r['grad']))<1e-8
 sv=svdvals(J);native_sv=np.array([float(a['singular_value'])for a in sing[(c,)]])
 err=np.max(abs(sv-native_sv))/max(sv[0],1e-300);stats['singular_max_relative_scale']=max(stats['singular_max_relative_scale'],err);assert err<1e-11
 rank=int(np.sum(sv>sv[0]*float(r['rank_tol'])));assert rank==int(r['rank'])
 prev=np.dot(fun(z0),fun(z0))/2
 for a in trace.get((c,),[]):
  j=int(a['trial']);vtrial=np.array([float(x['value'])for x in tp[(c,j)]])/sf
  assert np.all(vtrial>=pars['lower']*(1-1e-14)) and np.all(vtrial<=pars['upper']*(1+1e-14))
  f0=fun(np.log(vtrial));obj0=np.dot(f0,f0)/2;stats['trace_obj_abs']=max(stats['trace_obj_abs'],abs(obj0-float(a['objective'])));assert abs(obj0-float(a['objective']))<1e-9
  if int(a['accepted']):
   assert obj0<=prev+1e-12;prev=obj0
  trace_count+=1
 status=int(r['status']);statuses[(v,status)]+=1
 if rank<len(z):expected=1
 elif int(r['opt'])!=0:expected=4
 elif np.sqrt(2*obj)>float(r['train_tol']):expected=2
 elif eh>float(r['heldout_tol']):expected=3
 else:expected=0
 assert status==expected
 fit=least_squares(fun,z0,jac=jac,bounds=(lo,hi),xtol=1e-13,ftol=1e-13,gtol=1e-13,max_nfev=1500)
 sci_obj=np.dot(fit.fun,fit.fun)/2;sci_hold=np.linalg.norm((eval(fit.x,wh,L,D)[0]-yh)*whh);sci_rel=np.max(abs(np.exp(fit.x)-pars['fitted'])/np.maximum(pars['fitted'],1e-300))
 truth_err=np.max(abs(pars['truth']-pars['fitted'])/pars['truth'])
 if v in [0,2,3,4,6]:
  assert abs(sci_obj-obj)<2e-9,(c,sci_obj,obj)
  assert sci_rel<1e-4,(c,sci_rel)
 if v in [0,2,6]:assert truth_err<1e-8
 # Independent high-precision constitutive law and derivatives via mp.diff
 # on represented physical inputs; scaling variable is not assumed exact.
 pp=[mp.mpf(float(a['fitted']))for a in params[(c,)]]
 zz=[mp.log(x)for x in pp]
 def mp_eval(z,w):
  p=[mp.exp(x)for x in z];res=mp.mpc(p[0]);k=1
  for _ in range(L):
   a,b,g=p[k:k+3];res+=a*b*b/(b*b-w*w-mp.j*g*w);k+=3
  for _ in range(D):
   a,b=p[k:k+2];res+=a/(1-mp.j*w/b);k+=2
  return res
 for i in range(7):
  rr=der[(c,i)];omega=mp.mpf(float(rr[0]['omega']));val_mp=mp_eval(zz,omega)
  err=abs(complex(val_mp)-complex(float(rr[0]['eps_real']),float(rr[0]['eps_imag'])))/max(1.,abs(complex(val_mp)));stats['mp_value_rel_scale']=max(stats['mp_value_rel_scale'],err)
  for j,a in enumerate(rr):
   def fn(x):
    q=zz.copy();q[j]=x;return mp_eval(q,omega)
   d=mp.diff(fn,zz[j]);nd=complex(float(a['d_real']),float(a['d_imag']));err=abs(complex(d)-nd)/max(1.,abs(complex(d)));stats['mp_log_derivative_rel_scale']=max(stats['mp_log_derivative_rel_scale'],err);assert err<1e-10
   mp_count+=1
 rows.append([c,v,scale,rank,status,float(r['train_rms']),eh,obj,sci_obj,sci_hold,sci_rel,truth_err,sv[-1]/sv[0],int(fit.status)])
with open(out/'reference.csv','w')as f:
 wr=csv.writer(f);wr.writerow(['case','variant','scale','rank','status','training_rms','heldout_rms','native_objective','scipy_objective','scipy_heldout_rms','scipy_native_parameter_rel','native_truth_parameter_rel','smallest_largest_singular_ratio','scipy_status']);wr.writerows(rows)
print('cases',len(rows),'trace trials',trace_count,'mp derivative evaluations',mp_count,'status',statuses,'max independent discrepancies',dict(stats))
for v in range(8):
 q=[r for r in rows if r[1]==v];print('variant',v,'rank',[(r[3],r[4])for r in q],'native max train',max(r[5]for r in q),'native max hold',max(r[6]for r in q),'max truth error',max(r[11]for r in q),'min singular ratio',min(r[12]for r in q))
