"""Independent lossless thin-film spectral moments in exact rational arithmetic.

Equal real exterior index 1; exact R = (n^2-1)^2 sin^2(delta) /
(4*n^2+(n^2-1)^2 sin^2(delta)), delta=2*pi*n*k*d.
All selected |delta| < 1e-90: relative higher-order terms are negligible.
"""
import csv,json,math,subprocess,sys,itertools
from fractions import Fraction as F
from pathlib import Path
out=Path(sys.argv[1]);out.mkdir(parents=True,exist_ok=True)
programs=sys.argv[2:];assert len(programs)>=2
cases=list(itertools.product((.5,1.01,2.,4.),(1e-100,1e-150,1e-155,1e-160,1e-180,1e-220,1e-270,1e-300),
                             ((.5,2.),(1e6,3e6),(1e-6,8e-6),(1e8,1.1e8)),((1.,1.),(0.,1.),(4.,.1),(1e-200,1e200))))
rows=[(n,d,a,b,l,r) for n,d,(a,b),(l,r) in cases]
def reference(row):
    n,d,a,b,l,r=row
    assert 2*math.pi*n*b*d<1e-90
    aa,bb,ll,rr=map(F.from_float,(a,b,l,r))
    def integral(m):
        base=(bb**(m+1)-aa**(m+1))/(m+1)
        return ll*base+(rr-ll)/(bb-aa)*((bb**(m+2)-aa**(m+2))/(m+2)-aa*base)
    m0,m2,m3=(integral(m) for m in (0,2,3))
    contrast=abs(F.from_float(n)**2-1)
    log_expected=2*(math.log(math.pi)+math.log(float(contrast))+math.log(d))+math.log(float(m2/m0))
    return log_expected,float(m3/m2)
inputs=''.join(' '.join(repr(x) for x in row)+'\n' for row in rows)
(out/'inputs.txt').write_text(inputs)
outputs=[subprocess.check_output([p],input=inputs,text=True).splitlines() for p in programs]
assert all(len(run)==len(rows) for run in outputs)
data=[]
summaries=[]
for program,run in zip(programs,outputs):
    s={'cases':len(rows),'hold':0,'lost_finite_log':0,'lost_centroid':0,'max_log_error':0.,'max_centroid_relative_error':0.}
    for i,(row,line) in enumerate(zip(rows,run)):
        ex,cent=reference(row)
        if not line.startswith('PASS,'):s['hold']+=1;continue
        fraction,got,got_cent,t,evaluations=map(float,line.split(',')[1:])
        if not math.isfinite(got):s['lost_finite_log']+=1
        else:s['max_log_error']=max(s['max_log_error'],abs(got-ex))
        if not math.isfinite(got_cent):s['lost_centroid']+=1
        else:s['max_centroid_relative_error']=max(s['max_centroid_relative_error'],abs(got_cent-cent)/cent)
        data.append([Path(program).name,i,*row,ex,got,cent,got_cent,fraction,t,evaluations])
    (out/(Path(program).name+'-summary.json')).write_text(json.dumps(s,indent=2,sort_keys=True)+'\n')
    (out/(Path(program).name+'-output.csv')).write_text('\n'.join(run)+'\n')
    summaries.append(s);print(Path(program).name,s,flush=True)
with (out/'comparison.csv').open('w',newline='') as f:
    w=csv.writer(f);w.writerow(['program','case','index','thickness','k0','k1','rho0','rho1','analytic_log','native_log','analytic_centroid','native_centroid','native_fraction','native_transmission','evaluations']);w.writerows(data)
assert outputs[-2]==outputs[-1], 'candidate O0/O2 outputs differ'
s=summaries[-1];assert s['hold']==s['lost_finite_log']==s['lost_centroid']==0
assert s['max_log_error']<2e-10 and s['max_centroid_relative_error']<2e-11
if len(outputs)>2:
    ordinary=0
    for a,b in zip(outputs[0],outputs[-1]):
        if a.startswith('PASS,') and float(a.split(',')[1])>=sys.float_info.min:
            assert a==b;ordinary+=1
    (out/'ordinary-bitwise-controls.json').write_text(json.dumps({'baseline_normal_power_cases':ordinary,'unchanged':ordinary})+'\n')
