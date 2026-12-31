import csv, pathlib, sys, json, math
import numpy as np
from scipy.sparse import diags
from scipy.sparse.linalg import spsolve
from scipy.integrate import solve_bvp
d=pathlib.Path(sys.argv[1])
read=lambda f: np.atleast_1d(np.genfromtxt(d/(f+'.csv'),delimiter=',',names=True))
cases,nodes,faces,stages=[read(n) for n in ('cases','nodes','faces','stages')]
q=1.602176634e-19;eps0=8.8541878128e-12
results=[];checks=0;bvp_cache={}

def ref_solve(doping,gamma,left,right,seed):
    scale=np.maximum(np.maximum(1.,gamma),np.abs(doping[1:-1]))
    u=np.asarray(seed,float).copy();u[0]=left;u[-1]=right
    lo=min(np.arcsinh(doping).min(),left,right);hi=max(np.arcsinh(doping).max(),left,right)
    u=np.clip(u,lo,hi)
    def residual(v):return (gamma*((v[1:-1]-v[:-2])+(v[1:-1]-v[2:]))+np.sinh(v[1:-1])-doping[1:-1])/scale
    for k in range(240):
        r=residual(u)
        if np.max(np.abs(r))<=2e-11:return u
        J=diags([-gamma/scale[1:],(2*gamma+np.cosh(u[1:-1]))/scale,-gamma/scale[:-1]],[-1,0,1],format='csc')
        update=spsolve(J,-r)
        norm=np.linalg.norm(r)
        for j in range(60):
            trial=u.copy();trial[1:-1]=np.clip(u[1:-1]+update*2.**(-j),lo,hi)
            new=residual(trial)
            if np.linalg.norm(new)<norm or np.max(np.abs(new))<=2e-11:
                u=trial;break
        else:raise RuntimeError("independent nonlinear sparse line search stalled")
    raise RuntimeError("independent sparse Newton failed")

def continuum_bvp(kind,A,L):
    key=(kind,A,L)
    if key in bvp_cache:return bvp_cache[key]
    def source(x):return np.sinh(A)*(np.tanh((x-.5)*20.) if kind==1 else np.sin(4*np.pi*x))
    xx=np.linspace(0,1,257);guess=np.arcsinh(source(xx))
    def fun(x,y):return np.vstack([y[1],L*L*(np.sinh(np.clip(y[0],-80,80))-source(x))])
    def bc(a,b):return [a[0]-np.arcsinh(source(0)),b[0]-np.arcsinh(source(1))]
    def jac(x,y):return np.array([[np.zeros_like(x),np.ones_like(x)],[L*L*np.cosh(np.clip(y[0],-80,80)),np.zeros_like(x)]])
    b=solve_bvp(fun,bc,xx,np.vstack([guess,np.gradient(guess,xx)]),tol=2e-8,max_nodes=30000,fun_jac=jac)
    assert b.success,(key,b.message)
    bvp_cache[key]=b.sol
    return b.sol

for c in cases:
    i=int(c['id']);n=nodes[nodes['id']==i];f=faces[faces['id']==i];s=stages[stages['id']==i]
    assert len(n)==int(c['n'])+1 and len(f)==int(c['n'])
    vt,ni,ld=c['vt'],c['ni'],c['ld'];dx=c['length']/c['n'];gamma=(ld/dx)**2
    x=n['x']/c['length'];target=n['target_doping']/(2*ni);fraction=c['fraction'];kind=int(c['kind'])
    last=target if fraction==1 else np.sinh(fraction*np.arcsinh(target))
    bounds=lambda dat,t:(np.arcsinh(dat[0]) if np.isnan(c['left_target']) else t*c['left_target']/vt,np.arcsinh(dat[-1]) if np.isnan(c['right_target']) else t*c['right_target']/vt)
    lo,hi=bounds(last,fraction);dl,dh=bounds(target,1.)
    u=n['last_V']/vt;ud=n['direct_V']/vt
    assert np.allclose([u[0],u[-1]],[lo,hi],atol=2e-13,rtol=0)
    assert np.allclose([ud[0],ud[-1]],[dl,dh],atol=2e-13,rtol=0)
    def resid(v,data):
        scale=np.maximum(np.maximum(1.,gamma),np.abs(data[1:-1]))
        return float(np.max(np.abs((gamma*((v[1:-1]-v[:-2])+(v[1:-1]-v[2:]))+np.sinh(v[1:-1])-data[1:-1])/scale)))
    rn=resid(u,last);rd=resid(ud,target)
    assert abs(rn-c['last_res'])<=1e-11,(i,rn,c['last_res'])
    assert abs(rd-c['direct_res'])<=1e-10,(i,rd,c['direct_res'])
    assert rn<=1.1e-10
    assert bool(c['converged'])==(fraction==1)
    assert bool(c['direct_converged'])==(c['direct_res']<=1e-10)
    assert np.allclose(n['n']/ni,np.exp(u),rtol=3e-12,atol=0)
    assert np.allclose(n['p']/ni,np.exp(-u),rtol=3e-12,atol=0)
    scale=np.maximum.reduce([np.ones(len(u)),np.abs(last),np.abs(np.sinh(u))])
    assert np.max(np.abs((n['charge']/(2*q*ni)-(last-np.sinh(u)))/scale))<2e-11
    assert np.max(np.abs(f['field']*dx/vt+np.diff(u)))<1e-12
    # Discrete Gauss balance evaluated on actual last accepted problem; not
    # a claim of continuum error or measured electric field.
    charge=np.sum(n['charge'][1:-1])/(2*q*ni)
    flux=eps0*11.7*(f['field'][-1]-f['field'][0])/(2*q*ni*dx)
    gauss_defect=abs(charge-flux)/max(1,np.sum(np.abs(n['charge'][1:-1]))/(2*q*ni),abs(flux))
    gauss_bound=rn*np.sum(np.maximum(np.maximum(1.,gamma),np.abs(last[1:-1])))
    roundoff_bound=128*np.finfo(float).eps*(np.sum(np.abs(last)+np.abs(np.sinh(u)))+gamma*np.sum(np.abs(u))+1.)
    assert abs(charge-flux)<=gauss_bound+roundoff_bound,(i,gauss_defect,gauss_bound,roundoff_bound)
    # Independent initial field: continuum intrinsic/made-exact mean profile,
    # or local neutrality, never seeded from native numerical iterates.
    if kind==0:seed=4*np.arctanh(np.tanh(lo/4)*np.exp(-c['L']*x))
    elif kind==3 and fraction==1:seed=c['A']*np.sin(2*np.pi*x)
    else:seed=np.arcsinh(last)
    ref=ref_solve(last,gamma,lo,hi,seed)
    diff=float(np.max(np.abs(ref-u)))
    assert diff<3e-7,(i,diff)
    if c['converged'] and c['direct_converged']:
        assert np.max(np.abs(ud-u))<3e-7
    # Independent stage schedule and cumulative limits from raw history.
    prev=0.;step=c['initial_step']
    assert len(s)==int(c['stages']) and len(s)<=c['attempt_cap']
    for row in s:
        attempted=1. if step>=1-prev else prev+step
        assert abs(attempted-row['fraction'])<2e-15
        assert bool(row['accepted'])==(row['residual']<=1e-10)
        assert row['iters']<=c['stage_cap']
        if row['accepted']:prev=attempted;step=min(1-prev,step*c['growth'])
        else:step*=.5
        checks+=3
    assert abs(prev-fraction)<2e-15
    assert s['iters'].sum()==c['total_iters']<=c['budget'] and s['backtracks'].sum()==c['total_bt']
    assert (int(c['stop'])==0)==bool(c['converged'])
    if int(c['stop'])==1:assert len(s)==c['attempt_cap']
    if int(c['stop'])==2:assert c['total_iters']==c['budget']
    if int(c['stop'])==3:assert step<c['min_step']
    analytic_err=float('nan');collocation_err=float('nan')
    if c['converged']:
        if kind==0:ue=4*np.arctanh(np.tanh(c['A']/4)*np.exp(-c['L']*x));analytic_err=float(np.sqrt(np.mean((u-ue)**2)))
        elif kind==3:ue=c['A']*np.sin(2*np.pi*x);analytic_err=float(np.sqrt(np.mean((u-ue)**2)))
        if c['family']==3:
            ue=continuum_bvp(kind,c['A'],c['L'])(x)[0]
            collocation_err=float(np.sqrt(np.mean((u-ue)**2)))
    checks+=5*len(u)+len(f)+12
    results.append(dict(id=i,family=int(c['family']),kind=kind,L=float(c['L']),A=float(c['A']),n=int(c['n']),direct_converged=int(c['direct_converged']),converged=int(c['converged']),fraction=float(fraction),sparse_reference_max_u_error=diff,independent_residual=rn,gauss_relative_defect=gauss_defect,analytic_rms_u_error=analytic_err,collocation_rms_u_error=collocation_err,rejected_stages=int(sum(s['accepted']==0)),iters=int(c['total_iters'])))
with (d/'oracle.csv').open('w') as f:
    out=csv.DictWriter(f,fieldnames=results[0].keys());out.writeheader();out.writerows(results)
stress=[r for r in results if r['family']==0]
print(json.dumps(dict(cases=len(results),checks=checks,independent_BVPs=len(bvp_cache),stress_cases=len(stress),stress_direct_converged=sum(r['direct_converged'] for r in stress),stress_continuation_converged=sum(r['converged'] for r in stress),recovered=sum(not r['direct_converged'] and r['converged'] for r in stress),stress_with_rejected_stages=sum(r['rejected_stages']>0 and r['converged'] for r in stress),max_sparse_u_difference=max(r['sparse_reference_max_u_error'] for r in results),max_independent_residual=max(r['independent_residual'] for r in results),max_gauss_defect=max(r['gauss_relative_defect'] for r in results),representative=[r for r in results if (r['family']==1 and r['A']==6) or (r['family']==2 and r['A']==3 and r['L']==8) or (r['family']==3 and r['kind']==1 and r['A']==6)]),indent=2))
