import csv,mpmath as m,sys
m.mp.dps=80
maxerr=0.;minratio=1e30
for r in csv.DictReader(open(sys.argv[1])):
 a={k:m.mpf(float(v))for k,v in r.items()}
 K,M,k,t=a['K'],a['M'],a['k'],a['tau'];A=K-k*k*m.mpc(1,t)*M
 b=m.mpc(a['b_re'],a['b_im']);x=m.mpc(a['x_re'],a['x_im']);e=abs(x-b/A);r0=abs(b-A*x)
 err=float(abs(a['rn']-r0)/r0);maxerr=max(err,maxerr)
 ratios=[float(a['coef_bound']/e),float(a['m_bound']/(m.sqrt(M)*e)),float(a['km_bound']/(m.sqrt(K+k*k*M)*e))]
 minratio=min(minratio,*ratios)
 print(float(t),float(k),err,min(ratios))
print('Maximum small-loss residual relative discrepancy',maxerr,'minimum bound ratio',minratio)
# Numerical regression thresholds only, not an interval proof.
assert maxerr<1e-8 and minratio>1-1e-8
