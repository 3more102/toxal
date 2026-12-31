"""Independent nonlinear enthalpy/Kirchhoff method of lines; native field audit."""
import csv,sys,math
from pathlib import Path
import numpy as np
from scipy.sparse import diags
from scipy.integrate import solve_ivp
from scipy.sparse.linalg import spsolve

L,Wy,Wz,C0,K0,Q0,tp=.020,.002,.002,2e6,3.,3e6,20.
laws={"constant":(0.,0.),"capacity":(0.,.06),"combined":(.08,.06)}

def pulse(t):
    return np.sin(np.pi*t/tp)**2 if 0<=t<=tp else 0.

def reference(n, a, b):
    dx=L/n;x=(np.arange(n)+.5)*dx
    sinc=np.sin(np.pi*dx/(2*L))/(np.pi*dx/(2*L))
    spatial=np.sin(np.pi*x/L)*sinc
    def temperature(z):
        # Stable inverse constitutive law for enthalpy/C0.
        return z if b==0 else 2*z/(1+np.sqrt(1+2*b*z))
    def rhs(t,z):
        u=temperature(z);phi=u+.5*a*u*u
        left=np.r_[-phi[0],phi[:-1]];right=np.r_[phi[1:],-phi[-1]]
        return (K0/C0)*(left-2*phi+right)/dx**2+(Q0/C0)*spatial*pulse(t)
    t=np.linspace(0,40,81)
    sparsity=diags([np.ones(n-1),np.ones(n),np.ones(n-1)],[-1,0,1],format="csr")
    sol=solve_ivp(rhs,(0,40),np.zeros(n),method="BDF",t_eval=t,rtol=2e-10,atol=1e-11,jac_sparsity=sparsity)
    assert sol.success and np.all(np.isfinite(sol.y))
    return x,t,temperature(sol.y),sol.nfev

def reference_be(n,a,b,dt):
    """Independent conservative finite-volume BE on enthalpy, Newton solved."""
    dx=L/n;x=(np.arange(n)+.5)*dx
    spatial=np.sin(np.pi*x/L)*np.sinc(dx/(2*L))
    main=-2*np.ones(n);main[0]=main[-1]=-3.
    lap=diags([np.ones(n-1),main,np.ones(n-1)],[-1,0,1],format="csr")/dx**2
    identity=diags(np.ones(n),format="csr")
    z=np.zeros(n);hist=[z.copy()]
    def temperature(z):return z if b==0 else 2*z/(1+np.sqrt(1+2*b*z))
    for step in range(1,round(40/dt)+1):
        old=z.copy();load=Q0/C0*spatial*pulse(step*dt)
        for _ in range(30):
            u=temperature(z);w=u+.5*a*u*u
            residual=z-old-dt*(K0/C0*(lap@w)+load)
            if np.max(abs(residual))<1e-10:break
            derivative=(1+a*u)/(1+b*u)
            jac=identity-dt*K0/C0*(lap@diags(derivative,format="csr"))
            z-=spsolve(jac,residual)
        else:raise RuntimeError("independent Newton failed")
        hist.append(temperature(z).copy())
    return x,np.arange(len(hist))*dt,np.stack(hist,axis=1)

def exact_linear(t):
    lam=K0/C0*(np.pi/L)**2;w=2*np.pi/tp
    y=min(t,tp)
    amp=(Q0/C0)/2*((1-np.exp(-lam*y))/lam-(lam*np.cos(w*y)+w*np.sin(w*y)-lam*np.exp(-lam*y))/(lam**2+w**2))
    return amp*np.exp(-lam*max(0,t-tp))

def group_rows(file,keys):
    result={}
    for r in csv.DictReader(open(file)):
        result.setdefault(tuple(r[k] for k in keys),[]).append(r)
    return result

def storage(u,tri,volume,b):
    a=u[tri]
    return C0*np.sum(volume*(a.sum(1)/4+ b/2*((a.sum(1))**2+(a*a).sum(1))/20))

if __name__=="__main__":
    raw=Path(sys.argv[1]);out=Path(sys.argv[2]);out.mkdir(exist_ok=True)
    cgroup=group_rows(raw/"cells.csv",["nx"]);ngroup=group_rows(raw/"nodes.csv",["law","nx","dt","step"])
    stepgroup=group_rows(raw/"steps.csv",["law","nx","dt"])
    refs={}
    for law,(a,b) in laws.items():
        for n in (128,256,512):
            x,t,u,nfev=reference(n,a,b);refs[law,n]=(x,t,u)
            np.savez_compressed(out/f"{law}_{n}.npz",x=x,time=t,theta=u,nfev=nfev)
            print(law,n,"peak",float(u.max()+300),"RHS evaluations",nfev,flush=True)
    x,t,u=refs["constant",512]
    linear=np.array([exact_linear(v)*np.sin(np.pi*x/L) for v in t]).T
    exact_error=float(np.max(abs(linear-u)))
    print("uniform linear analytical amplitude max error on 512 FVM",exact_error)
    assert exact_error<.001
    be_refs={}
    for law,(a,b) in laws.items():
        for dt in (.5,1.,2.):
            x,t,u=reference_be(512,a,b,dt);be_refs[law,dt]=(x,t,u)
            np.savez_compressed(out/f"{law}_BE512_dt{dt}.npz",x=x,time=t,theta=u)
    # Same-step linear BE analytic recurrence confirms reference trajectory
    # rather than just final-state agreement.
    dt=.5
    x,t,u=be_refs["constant",dt]
    amp=[0.]
    lam=K0/C0*(np.pi/L)**2
    for timestamp in t[1:]:
        amp.append((amp[-1]+dt*Q0/C0*pulse(timestamp))/(1+dt*lam))
    be_error=float(np.max(abs(u-np.sin(np.pi*x/L)[:,None]*np.array(amp)[None,:])))
    print("linear discrete BE analytic reference max error K",be_error)
    assert be_error<.001
    metrics=[];audit_max=0.;ledger_max=0.;vol_error=0.;source_relative=0.;peak_errors=[]
    for (law,nx,dt),steps in stepgroup.items():
        a,b=laws[law];dtf=float(dt);n=int(nx)
        nr=ngroup[law,nx,dt,"0"];pts=np.array([[float(r[k]) for k in ["x_m","y_m","z_m"]] for r in nr])
        tri=np.array([[int(r[f"n{i}"]) for i in range(4)] for r in cgroup[(nx,)]])
        p=pts[tri];volume=abs(np.linalg.det(p[:,1:]-p[:,0,None]))/6
        vol_error=max(vol_error,abs(volume.sum()-L*Wy*Wz))
        assert abs(volume.sum()-L*Wy*Wz)<1e-18
        weights=np.zeros(len(pts));np.add.at(weights,tri.ravel(),np.repeat(volume/4,4))
        prev=np.zeros(len(pts));errlist=[];spatial_err=[];peaks=[];temporal_peak=0.;max_analytic=0.;max_transverse=0.
        rfx,rft,rfu=refs[law,512]
        bx,bt,bu=be_refs[law,dtf]
        cfx,cft,cfu=refs[law,256]
        ref_peak=float(rfu.max()+300)
        reference_interp_err=max(abs(rfu[:,i].max()-cfu[:,i].max()) for i in range(len(rft)))
        for row in steps:
            step=row["step"];time=float(row["time_s"]);j=round(time/.5)
            snap=ngroup[law,nx,dt,step]
            v=np.array([float(z["theta_K"]) for z in snap])
            assert np.all(np.isfinite(v))
            for xcoord in np.unique(pts[:,0]):
                local=v[pts[:,0]==xcoord]
                max_transverse=max(max_transverse,float(np.ptp(local)))
            previous_storage=storage(prev,tri,volume,b)
            current_storage=storage(v,tri,volume,b)
            dE=current_storage-previous_storage
            native_audit=float(row["physical_storage_J"])
            audit_max=max(audit_max,abs(dE-native_audit))
            source=float(row["source_J"]);dirich=float(row["dirichlet_J"])
            bal=dE-source-dirich
            ledger_max=max(ledger_max,abs(bal-float(row["physical_balance_J"])))
            exact_source=Q0*2*L/np.pi*Wy*Wz*dtf*pulse(time)
            if exact_source>1e-12:source_relative=max(source_relative,abs(source-exact_source)/exact_source)
            assert abs(float(row["peak_K"])-(300+v.max()))<1e-10
            assert abs(bal)<2e-7
            ref=np.interp(pts[:,0],np.r_[0,rfx,L],np.r_[0,rfu[:,j],0])
            errlist.append(np.sqrt(np.average((v-ref)**2,weights=weights)))
            b_ref=np.interp(pts[:,0],np.r_[0,bx,L],np.r_[0,bu[:,int(step)],0])
            spatial_err.append(np.sqrt(np.average((v-b_ref)**2,weights=weights)))
            peak_error=abs(v.max()-rfu[:,j].max());peak_errors.append(peak_error)
            peaks.append(v.max());temporal_peak=max(temporal_peak,peak_error)
            if law=="constant":
                exact=exact_linear(time)*np.sin(np.pi*pts[:,0]/L)
                max_analytic=max(max_analytic,float(np.max(abs(v-exact))))
            prev=v
        metrics.append([law,n,dtf,len(steps),300+max(peaks),ref_peak,temporal_peak,float(np.sqrt(np.mean(np.square(errlist)))),max_analytic,reference_interp_err,max_transverse,float(np.sqrt(np.mean(np.square(spatial_err))))])
    assert audit_max<5e-10 and ledger_max<5e-10
    print("max storage reconstruction difference J",audit_max,"ledger difference J",ledger_max,"mesh volume error m3",vol_error,"source relative quadrature error",source_relative)
    with open(out/"metrics.csv","w",newline="") as f:
        w=csv.writer(f);w.writerow(["law","nx","dt","steps","FEM_sampled_peak_K","FVM_sampled_peak_K","max_time_peak_abs_error_K","time_space_lumped_rms_K","max_analytical_error_K_constant_only","FVM256_512_max_peak_delta_K","max_transverse_nonuniformity_K","same_dt_BE_spatial_rms_K"]);w.writerows(metrics)
    print("audited",sum(len(v) for v in stepgroup.values()),"native accepted steps")
