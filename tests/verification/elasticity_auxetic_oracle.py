"""Exact rational prescribed unit-tetrahedron constitutive/energy/reaction oracle."""
from fractions import Fraction as F
from pathlib import Path
import csv,itertools,json,math,subprocess,sys
out=Path(sys.argv[1]);out.mkdir(parents=True,exist_ok=True)
programs=sys.argv[2:];assert len(programs)>=2
rows=list(itertools.product((1e-100,1.,1e100,2.3),
    (math.nextafter(-1.,0.),-1.+2.**-50,-1.+2.**-40,-.9999,-.9,-.5,0.,.25,.49,math.nextafter(.5,0.)),
    (2.**-20,.0625,-.125),range(5)))
def reference(row):
    E,nu,s,mode=row;E,nu,s=map(F.from_float,(E,nu,s))
    K=E/(3*(1-2*nu));mu=E/(2*(1+nu));V=F(1,6)
    t=[F(0)]*6;work=F(0)
    if mode in (0,1):
        q=s if mode==0 else -s;t[:3]=[3*K*q]*3;work=K*(3*q)**2
    elif mode==3:
        t[:2]=[2*mu*s,-2*mu*s];work=4*mu*s*s
    elif mode==4:
        t[3]=2*mu*s;work=4*mu*s*s
    xx,yy,zz,xy,yz,xz=t
    # Unit tetrahedron exact basis gradients, recovered cell internal forces.
    matrix=((xx,xy,xz),(xy,yy,yz),(xz,yz,zz))
    grads=((-1,-1,-1),(1,0,0),(0,1,0),(0,0,1))
    reactions=[V*sum(c*g for c,g in zip(row,gvec)) for gvec in grads for row in matrix]
    return list(map(float,[*t,V*work/2,*reactions]))
inputs=''.join(' '.join(repr(v) for v in row)+'\n' for row in rows)
(out/'inputs.txt').write_text(inputs)
runs=[subprocess.check_output([p],input=inputs,text=True).splitlines() for p in programs]
assert all(len(x)==len(rows) for x in runs)
data=[];summaries=[]
for exe,run in zip(programs,runs):
    s={'cases':len(rows),'native_hold':0,'wrong_nonzero_relative_gt1e-12':0,'spurious_nonzero':0,
       'lost_nonzero':0,'max_nonzero_relative_error':0.}
    for i,(row,line) in enumerate(zip(rows,run)):
        expected=reference(row)
        if not line.startswith('PASS,'):s['native_hold']+=1;continue
        got=list(map(float,line.split(',')[1:]));assert len(got)==len(expected)==19
        for j,(value,ex) in enumerate(zip(got,expected)):
            rel=abs(value-ex)/abs(ex) if ex else 0.
            if not math.isfinite(rel):rel=sys.float_info.max
            s['max_nonzero_relative_error']=max(s['max_nonzero_relative_error'],rel)
            if ex!=0 and rel>1e-12:s['wrong_nonzero_relative_gt1e-12']+=1
            if ex==0 and value!=0:s['spurious_nonzero']+=1
            if ex!=0 and value==0:s['lost_nonzero']+=1
            data.append([Path(exe).name,i,*row,j,ex,value,rel])
    summaries.append(s);print(Path(exe).name,s,flush=True)
    (out/(Path(exe).name+'-summary.json')).write_text(json.dumps(s,indent=2,sort_keys=True)+'\n')
    (out/(Path(exe).name+'-output.csv')).write_text('\n'.join(run)+'\n')
with (out/'comparison.csv').open('w',newline='') as f:
    w=csv.writer(f);w.writerow(['binary','case','E','nu','strain','mode','output','exact_rounded','native','relative_error']);w.writerows(data)
assert runs[-1]==runs[-2], 'candidate O0/O2 differ'
last=summaries[-1]
assert last['native_hold']==last['wrong_nonzero_relative_gt1e-12']==last['spurious_nonzero']==last['lost_nonzero']==0
