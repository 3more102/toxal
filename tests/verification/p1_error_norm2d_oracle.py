"""Exact rational P1 triangle mass/gradient norm oracle, no quadrature sharing."""
from fractions import Fraction as F
from decimal import Decimal,localcontext
from pathlib import Path
import random,math,itertools,subprocess,json,csv,sys
rng=random.Random(20270102)
out=Path(sys.argv[1]);out.mkdir(parents=True,exist_ok=True)
programs=sys.argv[2:];assert len(programs)>=2
cases=[]
def add(label,p,v,e=0.):
    cases.append((label,(*p[0],*p[1],*p[2],*v,e)))
def geometry(scale,skew,reverse=False):
    p=[(.125*scale,-.25*scale),(1.5*scale,.25*scale),(.375*scale,(1.25+skew)*scale)]
    if reverse:p[1],p[2]=p[2],p[1]
    return p
unit=[(0.,0.),(1.,0.),(0.,1.)]
for a in [1e-200,1e200,math.nextafter(0.,1.),1e308]:
    add("constant",unit,[a]*3)
add("mixed-sign",unit,[1e308,-1e308,1e308])
add("norm-overflow",unit,[1e308,-1e308,-1e308])
for scale in (1e-140,1e-80,1e-20,1.,1e20,1e80,1e140):
    for exponent in (-300,-200,-150,-80,0,80,150,200,300):
        a=10.**exponent
        for reverse in (False,True):
            p=geometry(scale,.375,reverse)
            add("range-constant",p,[a]*3)
            add("range-affine",p,[a,-.5*a,.25*a])
for exponent in (-900,-500,-100,0,100,500,900):
    offset=math.ldexp(1.,exponent)
    for scale in (1e-100,1.,1e100):
        p=geometry(scale,.125)
        for sign in (-1,1):
            e=sign*offset
            add("exact-offset",p,[e]*3,e)
            ulp=math.ulp(e)
            add("near-offset",p,[e,e+2*ulp,e-ulp],e)
for i in range(600):
    shape=geometry(math.ldexp(1.,rng.randint(-450,450)),rng.uniform(-.5,.5),bool(i%2))
    a=math.ldexp(rng.uniform(.5,1),rng.randint(-990,990))
    v=[rng.uniform(-1,1)*a for _ in range(3)]
    add("random-affine",shape,v)
def sqrt_round(v):
    if v==0:return 0.
    with localcontext() as ctx:
        ctx.prec=100
        return float((Decimal(v.numerator)/Decimal(v.denominator)).sqrt())
def reference(row):
    x0,y0,x1,y1,x2,y2,v0,v1,v2,exact=map(F.from_float,row)
    a,b,c,d=x1-x0,y1-y0,x2-x0,y2-y0
    det=a*d-b*c;area=abs(det)/2
    u=[v0-exact,v1-exact,v2-exact]
    l2sq=area*(sum(v*v for v in u)+u[0]*u[1]+u[0]*u[2]+u[1]*u[2])/6
    gx=((u[1]-u[0])*d-(u[2]-u[0])*b)/det
    gy=(a*(u[2]-u[0])-c*(u[1]-u[0]))/det
    h1sq=area*(gx*gx+gy*gy)
    return tuple(map(sqrt_round,(l2sq,h1sq,l2sq+h1sq)))
inputs=''.join(' '.join(repr(x) for x in row)+'\n' for _,row in cases)
(out/'inputs.txt').write_text(inputs)
outputs=[subprocess.check_output([p],input=inputs,text=True).splitlines() for p in programs]
assert all(len(run)==len(cases) for run in outputs)
data=[]
for program,run in zip(programs,outputs):
    counts={'cases':len(cases),'expected_hold':0,'unexpected_hold':0,'false_pass_overflow':0,'bad_normal_relative':0,'bad_subnormal_ulp':0,'spurious_zero_norm':0,'lost_nonzero_norm':0,'max_normal_relative_error':0.}
    for i,((label,row),line) in enumerate(zip(cases,run)):
        ref=reference(row);expected_hold=any(not math.isfinite(v) for v in ref)
        if expected_hold:counts['expected_hold']+=1
        if not line.startswith('PASS,'):
            if not expected_hold:counts['unexpected_hold']+=1
            continue
        if expected_hold:counts['false_pass_overflow']+=1;continue
        got=list(map(float,line.split(',')[1:]));assert len(got)==3
        for j,(ex,v) in enumerate(zip(ref,got)):
            rel=abs(v-ex)/abs(ex) if abs(ex)>=sys.float_info.min else 0.
            if not math.isfinite(rel):rel=sys.float_info.max
            counts['max_normal_relative_error']=max(counts['max_normal_relative_error'],rel)
            if ex==0 and v!=0:counts['spurious_zero_norm']+=1
            elif ex!=0 and v==0:counts['lost_nonzero_norm']+=1
            if abs(ex)>=sys.float_info.min and rel>5e-13:counts['bad_normal_relative']+=1
            elif 0<abs(ex)<sys.float_info.min and abs(v-ex)>2*math.ulp(ex):counts['bad_subnormal_ulp']+=1
            data.append([Path(program).name,i,label,j,ex,v,rel])
    (out/(Path(program).name+'-summary.json')).write_text(json.dumps(counts,indent=2,sort_keys=True)+'\n')
    (out/(Path(program).name+'-output.csv')).write_text('\n'.join(run)+'\n')
    print(Path(program).name,counts,flush=True)
with (out/'comparison.csv').open('w',newline='') as f:
    w=csv.writer(f);w.writerow(['binary','case','family','norm','exact_rounded','native','normal_relative_error']);w.writerows(data)
assert outputs[-1]==outputs[-2],"candidate O0/O2 differ"
last=json.loads((out/(Path(programs[-1]).name+'-summary.json')).read_text())
assert all(last[x]==0 for x in ('unexpected_hold','false_pass_overflow','bad_normal_relative','bad_subnormal_ulp','spurious_zero_norm','lost_nonzero_norm'))
