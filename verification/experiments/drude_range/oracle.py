"""Independent binary64 Drude validation with exact rational arithmetic."""
import csv, math, random, subprocess, sys
from fractions import Fraction
from pathlib import Path

fixed=[('overflow-square',1.,2.,2.**600,2.**800),('overflow-ratio',2.**-600,2.,1.,2.**600),('small-real-remainder',1.,1.,1.,2.**-100),('small-real-subnormal',1.,1.,1.,2.**-537),('zero-plasma',2.**-1074,2.,0.,2.**1023),('lossless',2.,1.,6.,0.),('true-overflow',2.**-1022,1.,2.**1023,0.),('overflow-cancels',1.,2.**1023,2.**512,0.),('negative-subnormal',1.,2.**-1074,2.**-536,0.),('imag-only-underflow',1.,2.,1.,2.**-1074)]
exps=[-1074,-1022,-600,-537,-300,-100,0,100,300,512,800,1023]
cases=fixed+[(f'grid-{i}-{j}-{k}',2.**e,1.,2.**p,2.**g) for i,e in enumerate(exps) for j,p in enumerate(exps) for k,g in enumerate(exps)]
rng=random.Random(20270102)
def sample():
    e=rng.randint(-1074,1022)
    return math.ldexp(1.+rng.random(),e)
cases += [(f'mixed-{i}',sample(),sample(),sample(),0. if i%7==0 else sample()) for i in range(1200)]
cases += [(f'ordinary-{i}',1.+i/11.,2.0+i/20.,3.+i/25.,i/41.) for i in range(100)]
def run(exe):
    inp=''.join(' '.join(x.hex() for x in row[1:])+'\n' for row in cases)
    out=subprocess.run([exe],input=inp,text=True,capture_output=True,check=True).stdout.splitlines()
    assert len(out)==len(cases)
    return out
def validate(rows):
    metrics={'finite':0,'overflow':0,'failed':0,'false_overflow':0,'bad_numeric':0}
    results=[]
    for (name,*x),line in zip(cases,rows):
        o,e,p,g=map(Fraction,x);d=o*o+g*g;delta=p*p/d;real=e-delta;imag=delta*g/o;scale=e+delta
        try:
            finite=math.isfinite(float(real)) and math.isfinite(float(imag))
        except OverflowError: finite=False
        parts=line.split(); good=False
        metrics['finite' if finite else 'overflow']+=1
        if not finite: good=parts==['overflow']
        elif parts[0]=='ok' and len(parts)==3:
            vr,vi=map(float.fromhex,parts[1:])
            good=(math.isfinite(vr) and math.isfinite(vi) and vi>=0 and
                  abs(Fraction(vr)-real)<=max(Fraction(2)**-1073,scale*Fraction(2)**-48) and
                  abs(Fraction(vi)-imag)<=max(Fraction(2)**-1073,imag*Fraction(2)**-48))
            if name.startswith('small-real'): good=good and vr==float(real)
        if not good:
            metrics['failed']+=1
            metrics['false_overflow' if finite and parts[0]=='overflow' else 'bad_numeric']+=1
        results.append([name,*[f.hex() for f in x],line,'PASS' if good else 'FAIL'])
    return metrics,results
if __name__=='__main__':
    baseline=run(sys.argv[1]); candidate=run(sys.argv[2])
    bm,_=validate(baseline); cm,rows=validate(candidate)
    ordinary=sum(a==b for a,b in zip(baseline[-100:],candidate[-100:]))
    print('baseline',bm,'candidate',cm,'ordinary exact text parity',ordinary)
    with open(sys.argv[3],'w',newline='') as f:
        w=csv.writer(f);w.writerow(['case','omega','epsinf','wp','gamma','native','result']);w.writerows(rows)
    assert cm['failed']==0 and bm['failed']>0
