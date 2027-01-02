"""Independent Fraction Gaussian elimination of periodic MAC Poisson equation."""
from fractions import Fraction as F
import argparse,csv,itertools,json,math,random,subprocess
from pathlib import Path

def exact(c):
    nx,ny,L,H,u,v=c;n=nx*ny;hx=F(L)/nx;hy=F(H)/ny
    u=list(map(F,u));v=list(map(F,v))
    A=[[F(1,n) for _ in range(n)] for _ in range(n)]
    b=[]
    for j in range(ny):
        for i in range(nx):
            k=i+nx*j;w=(i-1)%nx+nx*j;e=(i+1)%nx+nx*j
            s=i+nx*((j-1)%ny);t=i+nx*((j+1)%ny)
            A[k][k]+=2/hx**2+2/hy**2
            for q in (w,e):A[k][q]-=1/hx**2
            for q in (s,t):A[k][q]-=1/hy**2
            b.append(-((u[k]-u[w])/hx+(v[k]-v[s])/hy))
    # Exact mean-gauged SPD system; independent dense rational elimination.
    for k in range(n):
        for j in range(k+1,n):
            a=A[j][k]/A[k][k]
            for i in range(k+1,n):A[j][i]-=a*A[k][i]
            b[j]-=a*b[k]
    phi=[F(0)]*n
    for k in range(n-1,-1,-1):phi[k]=(b[k]-sum(A[k][i]*phi[i] for i in range(k+1,n)))/A[k][k]
    up=[];vp=[]
    for j in range(ny):
        for i in range(nx):
            k=i+nx*j;e=(i+1)%nx+nx*j;t=i+nx*((j+1)%ny)
            up.append(u[k]-(phi[e]-phi[k])/hx);vp.append(v[k]-(phi[t]-phi[k])/hy)
    assert sum(phi)==0
    return [list(map(float,a)) for a in (up,vp,phi)]

def run():
    ap=argparse.ArgumentParser();ap.add_argument('probe');ap.add_argument('output',type=Path);args=ap.parse_args()
    rng=random.Random(20270102);cases=[]
    for (nx,ny),(L,H),scale in itertools.product(((2,2),(2,3),(3,3),(3,4),(4,3),(5,4),(5,5)),
                                                    ((.5,2.),(1.5,1.),(8.,.125)),(2.**-20,1.,2.**20)):
        n=nx*ny
        for kind in range(3):
            if kind==0:u=[.5*scale]*n;v=[-.75*scale]*n
            elif kind==1:u=[scale*rng.randint(-8,8)/8 for _ in range(n)];v=[scale*rng.randint(-8,8)/8 for _ in range(n)]
            else:u=[scale if i==0 else 0. for i in range(n)];v=[-scale if i==n-1 else 0. for i in range(n)]
            cases.append((nx,ny,L,H,u,v))
    data=''.join(' '.join(map(str,[*c[:4],*c[4],*c[5]]))+'\n' for c in cases)
    outputs=subprocess.run([args.probe],input=data,text=True,capture_output=True,check=True).stdout.splitlines()
    assert len(outputs)==len(cases);args.output.mkdir(parents=True,exist_ok=True)
    (args.output/'inputs.txt').write_text(data);(args.output/'native.txt').write_text('\n'.join(outputs)+'\n')
    summary=dict(cases=len(cases),comparisons=0,hold=0,bad=0,max_scaled_velocity_error=0.,max_scaled_potential_error=0.,max_scaled_divergence=0.,max_scaled_orthogonality=0.,max_scaled_gradient_defect=0.,max_scaled_mean_drift=0.)
    with (args.output/'errors.csv').open('w',newline='') as f:
        writer=csv.writer(f);writer.writerow(['nx','ny','L','H','velocity_error','potential_error','divergence','orthogonality','gradient','mean_drift'])
        for c,line in zip(cases,outputs):
            nx,ny,L,H,u,v=c;n=nx*ny;hx=L/nx;hy=H/ny
            if line=='HOLD':summary['hold']+=1;continue
            a=list(map(float,line.split(',')[1:]));assert len(a)==3*n+12
            up=a[:n];vp=a[n:2*n];phi=a[2*n:3*n];db,da,dm,mu,mv,mp,eb,ea,ec,cross,energy,gmax=a[3*n:]
            truth=exact(c)
            su=max(*(abs(x) for x in u+v),1e-300);sp=max(*(abs(x) for x in truth[2]),su*max(hx,hy))
            sd=su*(1/hx+1/hy);se=su*su*L*H
            ev=max(abs(x-y)/su for aa,bb in zip((up,vp),truth[:2]) for x,y in zip(aa,bb))
            ep=max(abs(x-y)/sp for x,y in zip(phi,truth[2]))
            div=[];grad=[]
            for j in range(ny):
                for i in range(nx):
                    k=i+nx*j;w=(i-1)%nx+nx*j;s=i+nx*((j-1)%ny);e=(i+1)%nx+nx*j;t=i+nx*((j+1)%ny)
                    div.append((up[k]-up[w])/hx+(vp[k]-vp[s])/hy)
                    grad.extend((u[k]-up[k]-(phi[e]-phi[k])/hx,v[k]-vp[k]-(phi[t]-phi[k])/hy))
            dc=max(abs(x) for x in div)/sd
            orth=math.fsum(x*(a-x)+y*(b-y) for x,y,a,b in zip(up,vp,u,v))*hx*hy/se
            gc=max(abs(x) for x in grad)/su
            means=max(abs(math.fsum(x-y for x,y in zip(up,u))/n)/su,abs(math.fsum(x-y for x,y in zip(vp,v))/n)/su,abs(math.fsum(phi)/n)/sp)
            errors=(ev,ep,max(dc,dm/sd),max(abs(orth),abs(cross/se),abs(energy/se)),max(gc,gmax/su),max(means,abs(mu)/su,abs(mv)/su,abs(mp)/sp))
            for key,value in zip(('max_scaled_velocity_error','max_scaled_potential_error','max_scaled_divergence','max_scaled_orthogonality','max_scaled_gradient_defect','max_scaled_mean_drift'),errors):
                summary[key]=max(summary[key],value)
            summary['comparisons']+=3*n
            summary['bad']+=max(errors)>1e-11 or ea>eb+1e-11*se
            writer.writerow([nx,ny,L,H,*errors])
    (args.output/'summary.json').write_text(json.dumps(summary,indent=2)+'\n')
    print(json.dumps(summary,indent=2));assert not(summary['hold'] or summary['bad'])
if __name__=='__main__':run()
