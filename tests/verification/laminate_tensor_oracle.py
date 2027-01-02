"""Independent exact binary64 rational tensor oracle (no solver formula sharing)."""
from fractions import Fraction as F
import csv,itertools,json,math,random,subprocess,sys
from pathlib import Path
rng=random.Random(20270102)
output=Path(sys.argv[1]);programs=sys.argv[2:]
assert len(programs)>=2, "supply at least the candidate O2 and O0 probe binaries"
output.mkdir(parents=True,exist_ok=True)
cases=[]
def add(tag,ep,en,n):cases.append((tag,(*ep,*en,*n)))
def randv(lo=-1073,hi=1023):
    return math.ldexp(rng.uniform(.5,1),rng.randint(lo,hi))
for p in itertools.permutations(range(3)):
    for sign in [1,-1]:
        for e in (1e16,1e20,1e40,1e100,1e200,1e300):
            n=[1.,sign/math.sqrt(e),.5/math.sqrt(e)]
            add("near-axis",(e,.25*e),(1.,.1),[n[i] for i in p])
        for ep,en,n in [
            ((1e308,1e307),(1.,.5),(1e308,sign*1e-308,0.)),
            ((1e-300,1e-320),(1e300,1e299),(1e308,sign*1e-308,0.)),
            ((1e308,1e308),(1e-308,1e-308),(1.,sign*1e-154,1e-160)),
            ((math.nextafter(0,1),0.),(1.,0.),(1e308,sign*1e154,0.)),
        ]:add("range-extreme",ep,en,[n[i] for i in p])
for i in range(240):
    ep=(rng.uniform(.1,10),rng.uniform(0,1));en=(rng.uniform(.1,10),rng.uniform(0,1))
    n=[rng.uniform(-1,1) for _ in range(3)]
    add("ordinary",ep,en,n)
for i in range(600):
    ep=(randv(),randv() if i%3 else 0.)
    en=(randv(),randv() if i%5 else 0.)
    n=[rng.choice([-1.,1.])*randv() if rng.random()>.15 else 0. for _ in range(3)]
    if not any(n):n[0]=1.
    add("binary64-wide",ep,en,n)
for i in range(40):
    n=[math.ldexp(rng.choice([-1.,1.]),rng.randint(-20,20)) for j in range(3)]
    ep=(randv(-50,50),randv(-50,50));en=(randv(-50,50),randv(-50,50))
    for e in (-500,0,500):add("scale-invariant",ep,en,[math.ldexp(x,e) for x in n])
pairs=[(0,0),(1,1),(2,2),(0,1),(0,2),(1,2)]
def reference(v):
    epr,epi,enr,eni,*nx=map(F.from_float,v)
    den=sum(x*x for x in nx)
    out=[]
    for i,j in pairs:
        for ep,en in [(epr,enr),(epi,eni)]:
            a=nx[i]*nx[j]/den
            out.append(float(ep*(1-a)+en*a if i==j else (en-ep)*a))
    return out
input_data=''.join(' '.join(repr(x) for x in v)+'\n' for _,v in cases)
(output/'oracle-inputs.txt').write_text(input_data)
def execute(exe):
    lines=subprocess.check_output([exe],input=input_data,text=True).splitlines()
    assert len(lines)==len(cases)
    return lines
runs=[execute(e) for e in programs]
errors=[]
for program,lines in zip(programs,runs):
    counts={'cases':len(cases),'components':len(cases)*12,'hold_cases':0,'incorrect_components_gt4ulp':0,'lost_nonzero_components':0,'max_ulp_error':0.,'max_relative_normal_error':0.}
    for i,((tag,v),line) in enumerate(zip(cases,lines)):
        expected=reference(v)
        if not line.startswith('PASS,'):counts['hold_cases']+=1;continue
        values=list(map(float,line.split(',')[1:]));assert len(values)==len(expected)
        for j,(exp,actual) in enumerate(zip(expected,values)):
            if actual==exp:ulp=0.
            else:
                try:ulp=abs((F.from_float(actual)-F.from_float(exp))/F.from_float(math.ulp(exp)))
                except (OverflowError,ValueError):ulp=float('inf')
                try:ulp=float(ulp)
                except OverflowError:ulp=float('inf')
            if not math.isfinite(ulp):ulp=sys.float_info.max
            rel=abs(actual-exp)/abs(exp) if abs(exp)>=sys.float_info.min else 0.
            if not math.isfinite(rel):rel=sys.float_info.max
            counts['max_ulp_error']=max(counts['max_ulp_error'],ulp)
            counts['max_relative_normal_error']=max(counts['max_relative_normal_error'],rel)
            if ulp>4:counts['incorrect_components_gt4ulp']+=1
            if exp!=0 and actual==0:counts['lost_nonzero_components']+=1
            errors.append([Path(program).name,i,tag,j,repr(exp),repr(actual),repr(ulp),repr(rel)])
    (output/(Path(program).name+'-output.csv')).write_text('\n'.join(lines)+'\n')
    print(Path(program).name,counts,flush=True)
    (output/(Path(program).name+'-summary.json')).write_text(json.dumps(counts,indent=2,sort_keys=True)+'\n')
with (output/'comparison.csv').open('w',newline='') as f:
    writer=csv.writer(f);writer.writerow(['binary','case','family','component','exact_rounded','native','ulp_error','normal_relative_error']);writer.writerows(errors)
assert runs[-1]==runs[-2], 'candidate O0 and O2 differ'
last=json.loads((output/(Path(programs[-1]).name+'-summary.json')).read_text())
assert last['incorrect_components_gt4ulp']==last['hold_cases']==last['lost_nonzero_components']==0
