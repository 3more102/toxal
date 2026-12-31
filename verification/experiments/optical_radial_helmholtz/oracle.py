import sys,csv,os,collections
for key in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS"):os.environ[key]="1"
from pathlib import Path
import numpy as np
from scipy.special import jv,yv,jvp,yvp,hankel1
from scipy.linalg import solve_banded
from numpy.polynomial.legendre import leggauss
root=Path(sys.argv[1]);out=Path(sys.argv[2]);out.mkdir(exist_ok=True,parents=True)
fields=collections.defaultdict(list)
for r in csv.DictReader(open(root/'fields.csv')):fields[int(r['case'])].append([float(r[k])for k in ('x','re','im')])
Q,W=leggauss(12);t=(Q+1)/2
def fe(x,m,g):
 a=x[:-1];h=np.diff(x);mid=a+h/2
 xx=a[:,None]+h[:,None]*t;w=(m*m/xx-xx)*h[:,None]*W[None,:]/2
 a0=mid/h+np.sum(w*(1-t)**2,axis=1);a1=mid/h+np.sum(w*t*t,axis=1);off=-mid/h+np.sum(w*t*(1-t),axis=1)
 d=np.zeros(len(x),complex);d[:-1]+=a0;d[1:]+=a1;d[-1]-=x[-1]*g;n=len(x)-1
 mat=np.zeros((3,n),complex);mat[1]=d[1:];mat[0,1:]=off[1:];mat[2,:-1]=off[1:];rhs=np.zeros(n,complex);rhs[0]=-off[0]
 return np.r_[1,solve_banded((1,1),mat,rhs)],d,off
results=[];maxfe=maxrho=maxgamma=maxflux=maxbal=maxres=0.;max_gamma_im_rel=0.;minimum_flux=1e300
for s in csv.DictReader(open(root/'summary.csv')):
 c,m,n,bc,stretch=(int(s[k])for k in ('case','mode','N','boundary','stretch'));a,b=float(s['inner']),float(s['outer'])
 d=np.array(fields[c]);x=d[:,0];u=d[:,1]+1j*d[:,2]
 j,y=jv(m,b),yv(m,b);jp,yp=jvp(m,b),yvp(m,b);mag=np.hypot(j,y)
 g0=(j*jp+y*yp)/(mag*mag)+1j*2/(np.pi*b*mag*mag)
 if bc==0:g=g0
 elif bc==1:g=1j
 elif bc==2:g=-1/(2*b)+1j
 else:g=-1/(2*b)+1j*(1-(4*m*m-1)/(8*b*b))
 rho=0j if bc==0 else -(j+1j*y)/(j-1j*y)*(g0-g)/(np.conj(g0)-g)
 native_g=complex(float(s['gamma_re']),float(s['gamma_im']));native_rho=complex(float(s['rho_re']),float(s['rho_im']))
 ge=abs(native_g-g)/max(abs(g),1e-300);re=abs(native_rho-rho);gimrel=abs(native_g.imag-g.imag)/g.imag
 maxgamma=max(maxgamma,ge);maxrho=max(maxrho,re);max_gamma_im_rel=max(max_gamma_im_rel,gimrel)
 assert ge<2e-11 and re<2e-11 and gimrel<2e-11,(c,m,ge,re,gimrel)
 h=hankel1(m,x);outgoing=h/h[0];ref=(h+rho*np.conj(h))/(h[0]+rho*np.conj(h[0]))
 fem,diag,off=fe(x,m,g)
 e=float(np.max(abs(fem-u)));maxfe=max(maxfe,e);assert e<1e-8,(c,m,e)
 f_out=b*g.imag*abs(u[-1])**2
 minimum_flux=min(minimum_flux,f_out)
 fr=abs(float(s['output_flux'])-f_out)/max(f_out,1e-300);maxflux=max(maxflux,fr);assert fr<1e-10,(c,fr)
 rr=np.r_[diag[1:-1]*u[1:-1]+off[:-1]*u[:-2]+off[1:]*u[2:],diag[-1]*u[-1]+off[-1]*u[-2]]
 maxres=max(maxres,float(s['residual']));assert float(s['residual'])<1e-12
 if m<=8:maxbal=max(maxbal,float(s['flux_balance']))
 # Common observation region [2,6] for regular fixtures; full domain otherwise.
 keep=x<=min(6,b)
 rms=lambda v:np.sqrt(np.mean(abs(v)**2))
 results.append(dict(case=c,mode=m,inner=a,outer=b,N=n,stretch=stretch,boundary=bc,
   native_vs_independent_FE=e,native_vs_same_boundary_exact=rms(u-ref),native_vs_outgoing_common=rms((u-outgoing)[keep]),
   continuum_truncation_common=rms((ref-outgoing)[keep]),rho_abs=abs(rho),
   outer_flux=f_out,flux_balance=float(s['flux_balance']),native_residual=float(s['residual']),pivot_row_swaps=int(s['pivot_row_swaps']),
   independent_residual_max=np.max(abs(rr))))
with open(out/'reference.csv','w')as f:
 w=csv.DictWriter(f,fieldnames=results[0].keys());w.writeheader();w.writerows(results)
print('cases',len(results),'nodes',sum(len(q)for q in fields.values()),'max_FE',maxfe,'max_log_derivative_rel',maxgamma,'max_Im_log_derivative_rel',max_gamma_im_rel,'max_reflection_abs',maxrho,'max_flux_rel',maxflux,'ordinary_max_flux_balance',maxbal,'minimum_outer_flux',minimum_flux,'max_native_scaled_residual',maxres)
for m in [0,2,5,8]:
 print('mode',m)
 for b in [18.,36.,72.]:
  rr=[r for r in results if r['mode']==m and r['outer']==b and r['stretch']==0 and r['N']==round((b-2)/.05)]
  print('radius',b,'rho',[(r['boundary'],r['rho_abs'])for r in rr],'truncation',[(r['boundary'],r['continuum_truncation_common'])for r in rr])
  assert [r['rho_abs']for r in rr if r['boundary']==0]==[0.]
  assert rr[3]['rho_abs']<rr[1]['rho_abs'] and rr[3]['rho_abs']<rr[2]['rho_abs']
  q=[r for r in results if r['mode']==m and r['outer']==b and r['boundary']==0 and r['stretch']==0]
  assert q[0]['native_vs_same_boundary_exact']>3*q[1]['native_vs_same_boundary_exact'] and q[1]['native_vs_same_boundary_exact']>3*q[2]['native_vs_same_boundary_exact']
for r in results:
 if r['mode']>8:print('high-mode stress',r)
 if r['stretch']==2:print('coarse pivot stress',r)
assert any(r['pivot_row_swaps']>0 for r in results if r['stretch']==2)
