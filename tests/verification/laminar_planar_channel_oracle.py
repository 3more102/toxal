"""Independent rational piecewise-quadratic Newtonian channel integration."""
from fractions import Fraction as F
import argparse,csv,itertools,json,math,random,subprocess
from pathlib import Path

def exact(case):
    n,H,G,U0,U1,mu=case;H,G,U0,U1=map(F,(H,G,U0,U1));mu=list(map(F,mu));h=H/n
    # Integrate wall-to-wall velocity directly from tau(y)=tau0+G*y.
    R=sum(h/m for m in mu)
    M=sum(G*h*h*F(2*i+1,2)/m for i,m in enumerate(mu))
    tau0=(U1-U0-M)/R
    face=[U0];center=[];aver=[];shear=[tau0]
    for i,m in enumerate(mu):
        y=i*h;t=tau0+G*y
        # Polynomial primitive from the lower cell face, exact rational.
        center.append(face[-1]+(t*h/2+G*h*h/8)/m)
        aver.append(face[-1]+(t*h/2+G*h*h/6)/m)
        face.append(face[-1]+(t*h+G*h*h/2)/m)
        shear.append(t+G*h)
    return tuple(list(map(float,v)) for v in (center,aver,face,shear)),float(h*sum(aver))

def run():
    ap=argparse.ArgumentParser();ap.add_argument('probe');ap.add_argument('output',type=Path); args=ap.parse_args()
    rng=random.Random(20270102);cases=[]
    for n,H,G,(U0,U1),profile in itertools.product((1,2,3,8,17,32),(.125,1.,8.),(-8.,0.,8.),((0.,0.),(-1.,2.),(1.,1.),(1.,-1.)),range(5)):
        if profile==0:mu=[1.]*n
        elif profile==1:mu=[1. if i<n/2 else 4. for i in range(n)]
        elif profile==2:mu=[2.**rng.randint(-25,25) for i in range(n)]
        elif profile==3:mu=[2.**rng.randint(-100,100) for i in range(n)]
        else:mu=[2.**(-70 if i==n//2 else 70) for i in range(n)]
        cases.append((n,H,G,U0,U1,mu))
    inputs=''.join(' '.join(map(str,[*c[:-1],*c[-1]]))+'\n' for c in cases)
    outputs=subprocess.run([args.probe],input=inputs,text=True,capture_output=True,check=True).stdout.splitlines()
    assert len(outputs)==len(cases);args.output.mkdir(parents=True,exist_ok=True)
    (args.output/'inputs.txt').write_text(inputs);(args.output/'native.txt').write_text('\n'.join(outputs)+'\n')
    result=dict(cases=len(cases),field_comparisons=0,hold=0,bad=0,max_scaled_velocity_error=0.,max_scaled_shear_error=0.,max_scaled_flow_error=0.,max_scaled_momentum_defect=0.)
    with (args.output/'errors.csv').open('w',newline='') as f:
        writer=csv.writer(f);writer.writerow(['case','n','H','G','U0','U1','velocity_error','shear_error','flow_error','momentum_defect'])
        for k,(c,line) in enumerate(zip(cases,outputs)):
            n,H,G,U0,U1,mu=c
            if line=='HOLD':result['hold']+=1;continue
            vals=list(map(float,line.split(',')[1:]));assert len(vals)==4*n+5
            ref,flow=exact(c);center,avg,face,shear=ref
            uc=vals[:n];ua=vals[n:2*n];uf=vals[2*n:3*n+1];tau=vals[3*n+1:4*n+2];Q,m,g=vals[-3:]
            su=max(*(abs(x) for v in (center,avg,face) for x in v),1e-300)
            st=max(*(abs(x) for x in shear),abs(G*H),1e-300)
            sf=max(abs(flow),H*su,1e-300)
            eu=max(abs(x-y)/su for a,b in zip((uc,ua,uf),(center,avg,face)) for x,y in zip(a,b))
            et=max(abs(x-y)/st for x,y in zip(tau,shear));eq=abs(Q-flow)/sf
            audit=max(abs(tau[i+1]-tau[i]-G*H/n) for i in range(n))/st
            reported=max(abs(m),abs(g))/st;defect=max(audit,reported)
            result['field_comparisons']+=4*n+3
            for key,value in [('max_scaled_velocity_error',eu),('max_scaled_shear_error',et),('max_scaled_flow_error',eq),('max_scaled_momentum_defect',defect)]:
                result[key]=max(result[key],value)
            result['bad']+=max(eu,et,eq,defect)>1e-12
            writer.writerow([k,*c[:-1],eu,et,eq,defect])
    (args.output/'summary.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=2));assert not(result['hold'] or result['bad'])
if __name__=='__main__':run()
