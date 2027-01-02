"""Independent DFT diagonalization of the periodic finite-volume transport."""
import argparse,cmath,csv,itertools,json,math,random,subprocess
from pathlib import Path

def coefficients(n,length,a,D,scheme):
    k=D*n/length
    if scheme and a:
        p=abs(a)/k
        k=abs(a)*math.exp(-p)/(-math.expm1(-p))
    return k+max(a,0), k-min(a,0)

def reference(u,length,a,D,T,scheme,method,steps):
    n=len(u);h=length/n;dt=T/steps;l,r=coefficients(n,length,a,D,scheme)
    field=[0j]*n;continuous=[0j]*n;integral=[0j]*n
    for m in range(n):
        k=2*math.pi*m/n
        e=cmath.exp(1j*k)
        coeff=sum(v*cmath.exp(-1j*k*j) for j,v in enumerate(u))/n
        lam=(l*(e.conjugate()-1)+r*(e-1))/h
        z=dt*lam; q=1+z+(z*z/2 if method else 0)
        # Independent recurrence of each diagonalized complex mode.
        p=1+0j;s=0j
        for _ in range(steps):s+=p;p*=q
        f=(l-r*e)*dt*s*(1+z/2 if method else 1)
        exact=cmath.exp(lam*T)
        for j in range(n):
            phase=coeff*cmath.exp(1j*k*j)
            field[j]+=phase*p;continuous[j]+=phase*exact;integral[j]+=phase*f
    return [v.real for v in field],[v.real for v in integral],[v.real for v in continuous]

def run():
    ap=argparse.ArgumentParser();ap.add_argument('probe');ap.add_argument('output',type=Path);args=ap.parse_args()
    rng=random.Random(20270102)
    cases=[]
    for n,length,a,D,T,scheme,method in itertools.product((3,8,16,32),(.7,2.),(0.,.3,-.7,12.,-12.),(.01,.2),(.03,.2),(0,1),(0,1)):
        for kind in range(3):
            u=([.45+.35*math.cos(2*math.pi*i/n) for i in range(n)] if kind==0 else
               [1. if i<n//2 else 0. for i in range(n)] if kind==1 else [rng.random() for _ in range(n)])
            cases.append((n,length,a,D,T,.83,scheme,method,u))
    # Fixed-grid temporal convergence against the exact semidiscrete Fourier solution.
    for method,cfl in itertools.product((0,1),(.8,.4,.2,.1,.05)):
        n=32;u=[.45+.35*math.cos(2*math.pi*i/n) for i in range(n)]
        cases.append((n,1.,.3,.02,.2,cfl,1,method,u))
    data=''.join(' '.join(map(str,[*c[:-1],*c[-1]]))+'\n' for c in cases)
    runs=subprocess.run([args.probe],input=data,text=True,capture_output=True,check=True).stdout.splitlines()
    assert len(runs)==len(cases)
    args.output.mkdir(parents=True,exist_ok=True)
    (args.output/'inputs.txt').write_text(data);(args.output/'native.txt').write_text('\n'.join(runs)+'\n')
    counts=[0,0];max_u=max_f=max_balance=max_mass=0.;bad=hold=outside=cfl_bad=0
    convergence=[]
    with (args.output/'errors.csv').open('w',newline='') as out:
        writer=csv.writer(out);writer.writerow(['n','length','a','D','T','cap','flux','integrator','steps','max_field_error','max_ledger_error','balance','mass_drift','semidiscrete_error'])
        for j,(c,line) in enumerate(zip(cases,runs)):
            n,L,a,D,T,cap,scheme,method,u=c
            if line=='HOLD':hold+=1;continue
            v=list(map(float,line.split(',')[1:]));steps=int(v[0]);dt,actual=v[1:3]
            f=v[3:3+n];flux=v[3+n:3+2*n];drift,balance=v[-2:]
            expected,expected_flux,exact=reference(u,L,a,D,T,scheme,method,steps)
            eu=max(abs(x-y) for x,y in zip(f,expected));ef=max(abs(x-y) for x,y in zip(flux,expected_flux))
            audit=max(abs(L/n*(f[i]-u[i])+flux[i]-flux[i-1]) for i in range(n))
            mass=abs(L/n*math.fsum(x-y for x,y in zip(f,u)))
            semi=max(abs(x-y) for x,y in zip(f,exact))
            max_u=max(max_u,eu);max_f=max(max_f,ef);max_balance=max(max_balance,audit);max_mass=max(max_mass,mass)
            outside+=sum(x<min(u)-2e-15 or x>max(u)+2e-15 for x in f)
            cfl_bad+=actual>cap+1e-15 or abs(dt*steps-T)>1e-15
            bad+=max(eu,ef,audit,mass,abs(balance-audit),abs(abs(drift)-mass))>1e-11
            counts[method]+=n
            writer.writerow([*c[:-1],steps,eu,ef,audit,mass,semi])
            if j>=len(cases)-10:convergence.append((method,cap,steps,semi))
    summary=dict(cases=len(cases),field_and_flux_comparisons=counts,hold=hold,bad=bad,outside=outside,cfl_bad=cfl_bad,
                 max_field_error=max_u,max_integrated_face_flux_error=max_f,max_local_balance_defect=max_balance,max_mass_drift=max_mass,
                 fixed_spatial_grid_temporal_convergence=convergence)
    (args.output/'summary.json').write_text(json.dumps(summary,indent=2)+'\n')
    print(json.dumps(summary,indent=2));assert not(hold or bad or outside or cfl_bad)
    for method in (0,1):
        values=[c for c in convergence if c[0]==method]
        ratios=[math.log(x[3]/y[3])/math.log(y[2]/x[2]) for x,y in zip(values,values[1:])]
        assert min(ratios)> (.85 if method==0 else 1.85),ratios
if __name__=='__main__':run()
