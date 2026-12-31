import os
for key in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'):os.environ[key]='1'
import csv,sys,collections
import numpy as np
from scipy.linalg import expm
groups=collections.defaultdict(lambda:collections.defaultdict(list))
for r in csv.reader(open(sys.argv[1])):groups[int(r[1])][r[0]].append(r[2:])
rows=[];max_state=max_ledger=max_total=max_pol=0;node_steps=0;records=0
C=299792458.
for cid,g in sorted(groups.items()):
    a=g['R'][0];n,steps=map(int,a[:2]);dx,dt=map(float,a[2:4]);kind,stride=map(int,a[4:6]);amp=float(a[6])
    inputs=np.array(g['I'],float);eps,delta,omega,gamma,E,H,P,V=inputs[:,1:].T.copy();s=C*dt/dx
    forcing=np.array(g['F'],float)[:,2].reshape((steps,n))
    disp=delta>0;omega=omega[disp];d=omega*dt/2;gg=gamma[disp]*dt/2
    # Independent simultaneous Ampere, P and velocity midpoint equations.
    mat=np.zeros((sum(disp),3,3));mat[:,0,0]=eps[disp];mat[:,0,1]=1
    mat[:,1,1]=1;mat[:,1,2]=-d;mat[:,2,0]=-d*delta[disp];mat[:,2,1]=d;mat[:,2,2]=1+gg
    L={int(r[0]):np.array(r[1:],float) for r in g['L']}
    incoming=outgoing=damping=exchange=0.;ledger_error=0.;field_error=0.;initial=initial_pol=None
    escale=dx*max(abs(amp),1e-100)**2*n
    def energy(E,H,P,V):
        ee=dx/2*np.dot(eps,E*E);hh=dx/2*np.dot(H,H)
        corr=-dx*s/2*np.dot(H,np.roll(E,-1)-E)
        pp=dx/2*np.sum(P[disp]**2/delta[disp]);vv=dx/2*np.sum(V[disp]**2/delta[disp])
        return np.array([ee,hh,corr,pp,vv,ee+hh+corr,ee+hh+corr+pp+vv])
    def check(k):
        global records
        native=L[k];ref=np.r_[energy(E,H,P,V),incoming,outgoing,damping,exchange]
        scale=max(escale,np.max(abs(ref)),np.max(abs(native[:11])))
        err=np.max(abs(native[:11]-ref))/scale
        assert err<1e-10,(cid,k,err)
        assert native[13]<1e-11 and native[14]<1e-11,(cid,k,native[13:])
        records+=1
        return err
    ledger_error=max(ledger_error,check(0))
    for k in range(steps):
        oldE,oldP,oldV=E.copy(),P.copy(),V.copy()
        H=H-s*(np.roll(E,-1)-E)
        F=-s*(H-np.roll(H,1))+forcing[k]
        rhs=np.column_stack((eps[disp]*E[disp]+P[disp]+F[disp],
                             P[disp]+d*V[disp],
                             (1-gg)*V[disp]+d*delta[disp]*E[disp]-d*P[disp]))
        x=np.linalg.solve(mat,rhs[:,:,None])[:,:,0]
        E[disp]=x[:,0];P[disp]=x[:,1];V[disp]=x[:,2]
        E[~disp]+=F[~disp]/eps[~disp]
        W=dx*(oldE+E)/2*forcing[k];incoming+=sum(W[W>0]);outgoing-=sum(W[W<0])
        damping+=dx*np.sum(2*gg*((oldV[disp]+V[disp])/2)**2/delta[disp])
        exchange+=dx*np.dot((oldE+E)/2,P-oldP)
        if k+1 in L:ledger_error=max(ledger_error,check(k+1))
    native=np.array(g['O'],float)[:,1:];ref=np.column_stack((E,H,P,V))
    field_error=float(np.max(abs(native-ref))/max(abs(amp),1e-100));assert field_error<1e-10
    node_steps+=steps*n;max_state=max(max_state,field_error);max_ledger=max(max_ledger,ledger_error)
    mt=max(r[13] for r in L.values());mp=max(r[14] for r in L.values());max_total=max(max_total,mt);max_pol=max(max_pol,mp)
    cont=0.
    if kind==3:
        # Dimensionless time tau=1e14*t, exact driven continuous uniform ODE.
        # x=(E,P,V,sin(1.1tau),cos(1.1tau)).
        A=np.array([[0,0,-1.2/1.6,.1/1.6,0],
                    [0,0,1.2,0,0],[1.2*2.1,-1.2,-.3,0,0],
                    [0,0,0,0,1.1],[0,0,0,-1.1,0]])
        exact=expm(A*(steps*dt*1e14))@np.array([0,0,0,0,1])
        cont=float(np.linalg.norm(native[0,[0,2,3]]-exact[:3]))
    rows.append([cid,n,steps,kind,s,amp,ledger_error,field_error,mt,mp,incoming,outgoing,damping,cont])
with open(sys.argv[2],'w') as f:
    w=csv.writer(f);w.writerow(['case','n','steps','kind','s','amp','ledger_component_relative_error','state_normalized_error','total_relative_defect','polarization_relative_defect','source_in','source_out','damping','continuum_uniform_state_error']);w.writerows(rows)
refine=[r[-1] for r in rows if r[3]==3]
print('cases',len(rows),'node_steps',node_steps,'ledger_records',records,'max field normalized',max_state,'max component relative',max_ledger,'total defects',max_total,'material defects',max_pol)
print('driven uniform exact continuous state errors',refine,'refinement ratios',[a/b for a,b in zip(refine,refine[1:])])
assert all(2.8<a/b<5.2 for a,b in zip(refine,refine[1:]))
