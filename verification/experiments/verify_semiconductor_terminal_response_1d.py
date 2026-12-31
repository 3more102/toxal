import csv,pathlib,sys,json,math
import numpy as np
from scipy.sparse import diags
from scipy.sparse.linalg import spsolve
from scipy.linalg import eigvalsh_tridiagonal
d=pathlib.Path(sys.argv[1])
read=lambda f:np.atleast_1d(np.genfromtxt(d/(f+'.csv'),delimiter=',',names=True))
cases,nodes,faces,fd=[read(f) for f in ('cases','nodes','faces','finite_difference')]
q=1.602176634e-19;eps0=8.8541878128e-12
checks=0;out=[];fdout=[]

def solve_reference(data,gamma,lo,hi,initial):
    u=np.array(initial,float,copy=True);u[0]=lo;u[-1]=hi
    scale=np.maximum(np.maximum(1.,gamma),np.abs(data[1:-1]))
    lower=min(lo,hi,np.arcsinh(data).min());upper=max(lo,hi,np.arcsinh(data).max());u=np.clip(u,lower,upper)
    def res(v):return (gamma*((v[1:-1]-v[:-2])+(v[1:-1]-v[2:]))+np.sinh(v[1:-1])-data[1:-1])/scale
    for it in range(160):
        r=res(u)
        if np.max(np.abs(r))<=1e-13:return u
        J=diags([-gamma/scale[1:],(2*gamma+np.cosh(u[1:-1]))/scale,-gamma/scale[:-1]],[-1,0,1],format='csc')
        step=spsolve(J,-r);norm=np.linalg.norm(r)
        for bt in range(60):
            v=u.copy();v[1:-1]=np.clip(u[1:-1]+step*2.**(-bt),lower,upper)
            if np.linalg.norm(res(v))<norm:u=v;break
        else:
            if np.max(np.abs(r))<=1e-12:return u
            raise RuntimeError("reference equilibrium line search stalled")
    raise RuntimeError("reference equilibrium exhausted")

for c in cases:
    i=int(c['id']);n=nodes[nodes['id']==i];f=faces[faces['id']==i];z=fd[fd['id']==i]
    vt,ni,ld=c['vt'],c['ni'],c['ld'];eps=eps0*c['er'];dx=c['length']/c['n'];gamma=(ld/dx)**2;C0=eps/ld
    u=n['V']/vt;data=n['doping']/(2*ni);x=n['x']/c['length']
    lo,hi=c['left']/vt,c['right']/vt
    t=np.column_stack([n['t0'],n['t1']]);drho=np.column_stack([n['drho0'],n['drho1']])
    C=np.array([[c['c00'],c['c01']],[c['c10'],c['c11']]])
    edge=np.array([[c['e00'],c['e01']],[c['e10'],c['e11']]])
    elec=np.array([c['ql'],c['qr']]);edgeq=np.array([c['edgeql'],c['edgeqr']])
    assert np.allclose(u[[0,-1]],[lo,hi],rtol=0,atol=1e-12)
    if c['kind']==1:seed=4*np.arctanh(np.tanh(lo/4)*np.exp(-c['L']*x))
    else:seed=np.arcsinh(data)
    ur=solve_reference(data,gamma,lo,hi,seed)
    assert np.max(np.abs(ur-u))<2e-8,(i,np.max(np.abs(ur-u)))
    # Independent sparse Jacobian and two RHS with actual solved reference.
    diag=2*gamma+np.cosh(ur[1:-1]);off=np.full(len(diag)-1,-gamma)
    J=diags([off,diag,off],[-1,0,1],format='csc')
    rhs=np.zeros((len(diag),2));rhs[0,0]=gamma;rhs[-1,1]=gamma
    tr=np.vstack([[1.,0.],spsolve(J,rhs),[0.,1.]])
    assert np.max(np.abs(t-tr))<2e-8,(i,np.max(np.abs(t-tr)))
    assert np.min(t)>-2e-12 and np.max(t)<1+2e-12
    drr=-2*q*ni/vt*np.cosh(ur[:,None])*tr
    assert np.max(np.abs(drho-drr))/(max(1.,np.max(np.abs(drr))))<2e-8
    eC=eps/dx*np.vstack([tr[0]-tr[1],tr[-1]-tr[-2]])
    Cr=eC-dx/2*drr[[0,-1],:]
    assert np.max(np.abs(C-Cr))/C0<2e-6,(i,C/C0,Cr/C0)
    assert np.max(np.abs(edge-eC))/C0<2e-6
    assert np.max(np.abs(C-C.T))/C0<2e-10
    assert C[0,0]>0 and C[1,1]>0 and C[0,1]<=0 and C[1,0]<=0
    assert np.min(np.linalg.eigvalsh(C/C0))>0
    # Recompute raw edge charge plus half-cell charge correction from independent
    # reference equilibrium. This is distinct from the derivative computation.
    def terminal(v):
        rho=2*q*ni*(data-np.sinh(v))
        raw=eps*vt/dx*np.array([v[0]-v[1],v[-1]-v[-2]])
        return raw-dx/2*rho[[0,-1]], raw
    qr,er=terminal(ur)
    assert np.max(np.abs(elec-qr))/(C0*vt)<2e-7
    assert np.max(np.abs(edgeq-er))/(C0*vt)<2e-7
    assert np.max(np.abs(n['n']/ni-np.exp(u))/np.maximum(1,np.exp(u)))<2e-12
    assert np.max(np.abs(n['p']/ni-np.exp(-u))/np.maximum(1,np.exp(-u)))<2e-12
    assert np.max(np.abs(f['E']*dx/vt+np.diff(u)))<2e-12
    integ=lambda v:dx*(np.sum(v[1:-1],axis=0)+.5*(v[0]+v[-1]))
    charge_balance=float(np.sum(elec)+integ(n['rho']))
    dbal=np.sum(C,axis=0)+integ(drho)
    assert abs(charge_balance-c['balance'])/(C0*vt)<2e-12
    assert np.max(np.abs(dbal-np.array([c['dbal0'],c['dbal1']])))/C0<2e-12
    assert np.max(np.abs(dbal))/C0<2e-9
    # Gauss closure is bounded by the independently reconstructed residual sum
    # and floating-point output roundoff, not assumed exact for nonlinear solve.
    F=gamma*((u[1:-1]-u[:-2])+(u[1:-1]-u[2:]))+np.sinh(u[1:-1])-data[1:-1]
    residue_charge_bound=2*q*ni*dx*np.sum(np.abs(F))
    rr=128*np.finfo(float).eps*(np.sum(np.abs(elec))+dx*np.sum(np.abs(n['rho']))+2*q*ni*dx*np.sum(np.abs(data)+np.abs(np.sinh(u)))+C0*vt)
    assert abs(charge_balance)<=residue_charge_bound+rr,(i,charge_balance,residue_charge_bound,rr)
    lowest=float(eigvalsh_tridiagonal(diag,off,select='i',select_range=(0,0))[0])
    highest=float(eigvalsh_tridiagonal(diag,off,select='i',select_range=(len(diag)-1,len(diag)-1))[0])
    # Independent perturbed nonlinear equilibria from sparse reference seed,
    # central derivative of corrected terminal charges, not native analytic.
    maximum_fd_error=0.;maximum_native_fd_error=0.
    for h_u in (1e-3,1e-4,1e-5):
      for j in range(2):
        b0,b1=lo,hi
        vp=solve_reference(data,gamma,b0+(h_u if j==0 else 0),b1+(h_u if j==1 else 0),ur)
        vm=solve_reference(data,gamma,b0-(h_u if j==0 else 0),b1-(h_u if j==1 else 0),ur)
        qp,ep=terminal(vp);qm,em=terminal(vm)
        approx=(qp-qm)/(2*vt*h_u);approx_e=(ep-em)/(2*vt*h_u)
        a=z[(z['h_u']==h_u)&(z['col']==j)]
        native_fd=a['central'];native_edge=a['edgecentral']
        assert len(a)==2
        # Verify recorded FD rows arithmetic and native/independent field solve comparisons.
        assert np.max(np.abs(native_fd-(a['plus']-a['minus'])/(2*vt*h_u)))/C0<2e-8
        assert np.max(np.abs(native_fd-approx))/C0<3e-4,(i,h_u,j,native_fd/C0,approx/C0)
        assert np.max(np.abs(native_edge-approx_e))/C0<3e-4
        err=float(np.max(np.abs(approx-C[:,j]))/C0)
        native_err=float(np.max(np.abs(native_fd-C[:,j]))/C0)
        maximum_fd_error=max(maximum_fd_error,err);maximum_native_fd_error=max(maximum_native_fd_error,native_err)
        assert err<3e-4
        fdout.append(dict(id=i,h_u=h_u,column=j,max_independent_fd_error_C0=err,max_native_fd_error_C0=native_err))
        checks+=10
    analytical_self=float('nan');edge_analytical_self=float('nan');analytical_cross=float('nan')
    if c['kind'] in (0,4,5):
        self_exact=1/math.tanh(c['L']);cross_exact=-1/math.sinh(c['L'])
        analytical_self=abs(C[0,0]/C0-self_exact);edge_analytical_self=abs(edge[0,0]/C0-self_exact);analytical_cross=abs(C[0,1]/C0-cross_exact)
    out.append(dict(id=i,kind=int(c['kind']),L=float(c['L']),A=float(c['A']),n=int(c['n']),T=float(c['T']),ni=float(ni),
         max_u_difference=float(np.max(np.abs(ur-u))),max_tangent_difference=float(np.max(np.abs(tr-t))),
         max_cap_difference_C0=float(np.max(np.abs(C-Cr))/C0),max_independent_fd_error_C0=maximum_fd_error,
         max_native_fd_error_C0=maximum_native_fd_error,charge_balance_normalized=abs(charge_balance)/(C0*vt),
         derivative_balance_normalized=float(np.max(np.abs(dbal))/C0),condition_2=highest/lowest,
         corrected_self_error=analytical_self,edge_self_error=edge_analytical_self,mutual_error=analytical_cross))
    checks+=7*len(n)+len(f)+21
for name,rows in [('oracle',out),('fd_oracle',fdout)]:
 with (d/(name+'.csv')).open('w') as f:
  w=csv.DictWriter(f,fieldnames=rows[0].keys());w.writeheader();w.writerows(rows)
print(json.dumps(dict(cases=len(out),checks=checks,max_u_difference=max(r['max_u_difference'] for r in out),max_tangent_difference=max(r['max_tangent_difference'] for r in out),max_cap_difference_C0=max(r['max_cap_difference_C0'] for r in out),max_independent_fd_error_C0=max(r['max_independent_fd_error_C0'] for r in out),max_native_fd_error_C0=max(r['max_native_fd_error_C0'] for r in out),max_charge_balance_normalized=max(r['charge_balance_normalized'] for r in out),max_derivative_balance_normalized=max(r['derivative_balance_normalized'] for r in out),condition_range=[min(r['condition_2'] for r in out),max(r['condition_2'] for r in out)],mesh_study=[r for r in out if r['kind']==0 and r['L']==2.]),indent=2))
