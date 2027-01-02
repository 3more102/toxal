"""Independent tensor Fourier-mode propagation and integrated face ledger."""
import argparse,cmath,csv,itertools,json,math,random,subprocess
from pathlib import Path

def coefficients(h,a,D,scheme):
    g=D/h
    if scheme and a:
        pe=abs(a)/g
        g=abs(a)*math.exp(-pe)/(-math.expm1(-pe))
    return g+max(a,0),g-min(a,0)

def reference(c,steps):
    nx,ny,L,H,a,b,Dx,Dy,T,cap,scheme,method,u=c
    n=nx*ny;dx=L/nx;dy=H/ny;dt=T/steps
    lx,rx=coefficients(dx,a,Dx,scheme);ly,ry=coefficients(dy,b,Dy,scheme)
    field=[0j]*n;ix=[0j]*n;iy=[0j]*n
    for kx in range(nx):
      for ky in range(ny):
        ex=cmath.exp(2j*math.pi*kx/nx);ey=cmath.exp(2j*math.pi*ky/ny)
        phase=[ex**i*ey**j for j in range(ny) for i in range(nx)]
        amp=sum(x*z.conjugate() for x,z in zip(u,phase))/n
        lam=(lx*(ex.conjugate()-1)+rx*(ex-1))/dx+(ly*(ey.conjugate()-1)+ry*(ey-1))/dy
        z=dt*lam;q=1+z+(z*z/2 if method else 0)
        power=1+0j;total=0j
        for _ in range(steps):total+=power;power*=q
        factor=dt*total*(1+z/2 if method else 1)
        fx=(lx-rx*ex)*dy*factor;fy=(ly-ry*ey)*dx*factor
        for i,p in enumerate(phase):
            w=amp*p;field[i]+=w*power;ix[i]+=w*fx;iy[i]+=w*fy
    return tuple([x.real for x in seq] for seq in (field,ix,iy))

def run():
    ap=argparse.ArgumentParser();ap.add_argument('probe');ap.add_argument('output',type=Path);args=ap.parse_args()
    rng=random.Random(20270102);cases=[]
    for (nx,ny),(L,H),(a,b),(Dx,Dy),T,scheme,method in itertools.product(
        ((3,3),(4,7),(7,4),(8,9)),((.7,1.3),(2.,.6)),((0.,0.),(.3,-.7),(-12.,8.),(8.,-12.)),
        ((.01,.2),(.2,.01)),(.03,.2),(0,1),(0,1)):
        n=nx*ny
        for kind in range(3):
            u=[.45+.35*math.cos(2*math.pi*(i/nx+j/ny)) for j in range(ny) for i in range(nx)] if kind==0 else [1. if k==0 else 0. for k in range(n)] if kind==1 else [rng.random() for _ in range(n)]
            cases.append((nx,ny,L,H,a,b,Dx,Dy,T,.83,scheme,method,u))
    inputs=''.join(' '.join(map(str,[*c[:-1],*c[-1]]))+'\n' for c in cases)
    outputs=subprocess.run([args.probe],input=inputs,text=True,capture_output=True,check=True).stdout.splitlines()
    assert len(outputs)==len(cases)
    args.output.mkdir(parents=True,exist_ok=True)
    (args.output/'inputs.txt').write_text(inputs);(args.output/'native.txt').write_text('\n'.join(outputs)+'\n')
    summaries=dict(cases=len(cases),comparisons_field=0,comparisons_face_ledger=0,hold=0,bad=0,outside=0,cfl_bad=0,max_field_error=0.,max_ledger_error=0.,max_local_defect=0.,max_mass_drift=0.)
    with (args.output/'errors.csv').open('w',newline='') as out:
        writer=csv.writer(out);writer.writerow(['nx','ny','L','H','a','b','Dx','Dy','duration','cap','scheme','time','steps','field_error','ledger_error','mass_drift','cell_defect'])
        for c,line in zip(cases,outputs):
            nx,ny,L,H,a,b,Dx,Dy,T,cap,scheme,method,u=c;n=nx*ny
            if line=='HOLD':summaries['hold']+=1;continue
            vals=list(map(float,line.split(',')[1:]));steps=int(vals[0]);dt,cfl=vals[1:3]
            f=vals[3:3+n];ix=vals[3+n:3+2*n];iy=vals[3+2*n:3+3*n];d,m=vals[-2:]
            expected=reference(c,steps)
            eu=max(abs(x-y) for x,y in zip(f,expected[0]));ef=max(abs(x-y) for field,ref in zip((ix,iy),expected[1:]) for x,y in zip(field,ref))
            area=L*H/n
            audit=max(abs(area*(f[i+nx*j]-u[i+nx*j])+ix[i+nx*j]-ix[(i-1)%nx+nx*j]+iy[i+nx*j]-iy[i+nx*((j-1)%ny)]) for j in range(ny) for i in range(nx))
            drift=abs(area*math.fsum(x-y for x,y in zip(f,u)))
            summaries['comparisons_field']+=n;summaries['comparisons_face_ledger']+=2*n
            summaries['max_field_error']=max(summaries['max_field_error'],eu);summaries['max_ledger_error']=max(summaries['max_ledger_error'],ef)
            summaries['max_local_defect']=max(summaries['max_local_defect'],audit);summaries['max_mass_drift']=max(summaries['max_mass_drift'],drift)
            summaries['bad']+=max(eu,ef,audit,drift,abs(audit-m),abs(drift-abs(d)))>1e-11
            summaries['outside']+=sum(x<min(u)-2e-15 or x>max(u)+2e-15 for x in f)
            summaries['cfl_bad']+=cfl>cap+1e-15 or abs(dt*steps-T)>1e-15
            writer.writerow([*c[:-1],steps,eu,ef,drift,audit])
    (args.output/'summary.json').write_text(json.dumps(summaries,indent=2)+'\n')
    print(json.dumps(summaries,indent=2))
    assert not any(summaries[x] for x in ('hold','bad','outside','cfl_bad'))
if __name__=='__main__':run()
