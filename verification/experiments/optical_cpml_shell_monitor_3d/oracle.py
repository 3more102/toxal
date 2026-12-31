import os
for k in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'):os.environ[k]='1'
import csv,sys,collections
import numpy as np
groups=collections.defaultdict(lambda:collections.defaultdict(list))
for r in csv.reader(open(sys.argv[1])):groups[int(r[1])][r[0]].append(r[2:])
rows=[];max_field=max_energy=max_history=max_quad=max_bound=0;total_samples=0
for cid,g in sorted(groups.items()):
    r=g['R'][0];nx,ny,nz=map(int,r[:3]);dt,eps=map(float,r[3:5]);steps,first,last,stride,kind,pulse=map(int,r[5:11]);N=nx*ny*nz;shape=(nz,ny,nx)
    params=np.array(g['P'],float);dx=params[:,1];th=params[:,2].astype(int);sigma=params[:,3];alpha=params[:,4];kappa=params[:,5];order=params[:,6]
    f=np.array(g['F'],float).reshape(N,3,10);E=f[:,:,2].T.reshape((3,)+shape).copy();H=f[:,:,3].T.reshape((3,)+shape).copy()
    EM=np.zeros((3,2)+shape);HM=EM.copy();s=299792458.*dt/dx;vol=np.prod(dx)
    zz,yy,xx=np.indices(shape,dtype=float);coords=[xx,yy,zz];dimen=[nx,ny,nz]
    coeff={}
    for mag in (False,True):
        for d in range(3):
            pos=coords[d]+.5*mag
            grade=np.maximum(0,np.maximum((th[d]-pos)/max(th[d],1),(pos-(dimen[d]-th[d]))/max(th[d],1))) if th[d] else np.zeros(shape)
            sig=sigma[d]*dt*grade**order[d]
            kk=1+(kappa[d]-1)*grade**order[d];al=np.where(grade>0,alpha[d]*dt*(1-grade),0)
            rate=sig/kk+al
            active=sig>0
            aa=np.zeros(shape);aa[active]=(sig[active]/kk[active])/(sig[active]+kk[active]*al[active])*np.expm1(-rate[active])
            bb=np.where(active,np.exp(-rate),1)
            coeff[mag,d]=(bb,aa,1/kk,active)
    masks={}
    for mag in (False,True):
        for a in range(3):
            shell=np.zeros(shape,dtype=int)
            for d in range(3):
                if th[d]:
                    pos=coords[d]+.5*(d!=a if mag else d==a)
                    shell+=(pos<th[d])|(pos>dimen[d]-th[d])
            masks[mag,a]=shell
    countsE=np.zeros(4,int);countsH=countsE.copy();countsMem=countsE.copy()
    for a in range(3):
        for mag in (False,True):
            shell=masks[mag,a];ct=np.bincount(shell.ravel(),minlength=4)
            if mag:countsH+=ct
            else:countsE+=ct
            for b in range(2):
                d=(a+b+1)%3;active=coeff[mag,d][3]
                countsMem+=np.bincount(shell[active],minlength=4)
    def measure():
        field=np.zeros(4);hist=np.zeros(4)
        for a in range(3):
            for mag,Q,M in [(False,E,EM),(True,H,HM)]:
                shell=masks[mag,a].ravel()
                field+=np.bincount(shell,weights=((1 if mag else eps)*Q[a]**2).ravel(),minlength=4)*vol/2
                hist+=np.bincount(shell,weights=np.sum(M[a]**2,axis=0).ravel(),minlength=4)
        return field,hist
    def advance():
        for a in range(3):
            b=(a+1)%3;c=(a+2)%3
            db=np.roll(E[c],-1,axis=2-b)-E[c];dc=np.roll(E[b],-1,axis=2-c)-E[b]
            for ix,d,raw in [(0,b,db),(1,c,dc)]:
                bb,aa,kk,_=coeff[True,d];HM[a,ix]=bb*HM[a,ix]+aa*raw
            H[a]-=s[b]*(coeff[True,b][2]*db+HM[a,0])-s[c]*(coeff[True,c][2]*dc+HM[a,1])
        for a in range(3):
            b=(a+1)%3;c=(a+2)%3
            db=H[c]-np.roll(H[c],1,axis=2-b);dc=H[b]-np.roll(H[b],1,axis=2-c)
            for ix,d,raw in [(0,b,db),(1,c,dc)]:
                bb,aa,kk,_=coeff[False,d];EM[a,ix]=bb*EM[a,ix]+aa*raw
            E[a]+=(s[b]*(coeff[False,b][2]*db+EM[a,0])-s[c]*(coeff[False,c][2]*dc+EM[a,1]))/eps
    trace=[];history=[]
    initial=sum(measure()[0])
    for t in range(steps+1):
        if first<=t<=last:
            e,h=measure();trace.append(e);history.append(h)
        if t<steps:advance()
    final=sum(measure()[0]);trace=np.array(trace);history=np.array(history)
    native=np.array(g['L'],float).reshape(-1,4,4);idx=native[:,0,0].astype(int)-first
    expected=list(range(0,last-first+1,stride))
    if expected[-1]!=last-first:expected.append(last-first)
    assert list(idx)==expected
    scale=max(initial,final,np.max(trace),1e-300)
    err_energy=max(np.max(abs(trace[idx]-native[:,:,2]))/scale,abs(initial-float(r[11]))/scale,abs(final-float(r[12]))/scale)
    err_history=np.max(abs(history[idx]-native[:,:,3]))/max(np.max(history),1e-300)
    assert err_energy<1e-11 and err_history<1e-11,(cid,err_energy,err_history)
    native_final=f[:,:,4:].transpose(1,2,0).reshape((3,6)+shape)
    expected_final=np.stack((E,H,EM[:,0],HM[:,0],EM[:,1],HM[:,1]),axis=1)
    err_field=np.max(abs(native_final-expected_final));assert err_field<2e-12,(cid,err_field)
    S=np.array(g['S'],float)
    assert np.array_equal(S[:,1:4],np.stack((countsE,countsH,countsMem),axis=1))
    fine=np.trapezoid(trace,dx=dt,axis=0);sparse=np.trapezoid(trace[idx],x=idx*dt,axis=0)
    bound=np.zeros(4)
    for a,b in zip(idx,idx[1:]):
        if b-a>1:bound+=(b-a)*dt*np.ptp(trace[a:b+1],axis=0)
    bd=64*np.finfo(float).eps*(np.abs(fine)+np.abs(sparse));bound+=bd
    qscale=max(np.max(fine),np.max(sparse),1e-300)
    integral_err=max(np.max(abs(fine-S[:,4])),np.max(abs(sparse-S[:,5])))/qscale
    bound_err=np.max(abs(bound-S[:,7]))/qscale
    assert integral_err<1e-11 and bound_err<1e-11
    assert np.all(S[:,6]<=S[:,7]+1e-30*qscale)
    assert np.max(abs(np.max(trace,axis=0)-S[:,8]))/scale<1e-11
    rel=np.divide(abs(fine-sparse),fine,out=np.zeros(4),where=fine>0)
    rows.append([cid,kind,pulse,stride,first,last,N,steps,err_field,err_energy,err_history,integral_err,bound_err,float(max(rel)),float(sum(fine)),float(sum(fine[1:])/sum(fine))])
    total_samples+=len(idx)*4
    max_field=max(max_field,err_field);max_energy=max(max_energy,err_energy);max_history=max(max_history,err_history);max_quad=max(max_quad,integral_err);max_bound=max(max_bound,bound_err)
with open(sys.argv[2],'w') as f:
    w=csv.writer(f);w.writerow(['case','kind','pulse','stride','first','last','cells','steps','field_error','energy_relative_error','memory_relative_error','integral_relative_error','bound_relative_error','max_sparse_relative_difference','window_integral','collar_window_proxy_fraction']);w.writerows(rows)
print('cases',len(rows),'cell_steps',sum(r[6]*r[7] for r in rows),'shell_snapshots',total_samples,'max field error',max_field,'energy relative',max_energy,'memory relative',max_history,'integral relative',max_quad,'bound relative',max_bound)
print('max sparse relative error observed',max(r[13] for r in rows))
for r in rows:print(r[:6],r[13:])
