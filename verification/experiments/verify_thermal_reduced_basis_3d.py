import csv,pathlib,sys,json
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve
d=pathlib.Path(sys.argv[1])
read=lambda f:np.atleast_1d(np.genfromtxt(d/(f+'.csv'),delimiter=',',names=True))
meshes,nodes,cells,training,held,fields=[read(f) for f in ('meshes','nodes','cells','training','heldout','fields')]
results=[];checks=0;rank_diagnostics=[]
for m in meshes:
    mid=m['mesh'];n=nodes[nodes['mesh']==mid];e=cells[cells['mesh']==mid];h=held[held['mesh']==mid];t=training[training['mesh']==mid]
    xyz=np.column_stack([n[k] for k in ('x','y','z')]);N=len(n);free=n['fixed']==0
    conn=np.column_stack([e[f'n{k}'] for k in range(4)]).astype(int);verts=xyz[conn]
    mat=np.concatenate([np.ones((len(e),4,1)),verts],axis=2)
    grad=np.linalg.inv(mat)[:,1:,:].transpose(0,2,1)
    volume=np.abs(np.linalg.det(verts[:,1:]-verts[:,:1]))/6
    S=np.einsum('eik,ejk,e->eij',grad,grad,volume)
    rows=np.repeat(conn,4,axis=1).ravel();cols=np.tile(conn,(1,4)).ravel()
    K=[coo_matrix(((S*e[f'k{j}'][:,None,None]).ravel(),(rows,cols)),shape=(N,N)).tocsr() for j in range(2)]
    Q=[np.bincount(conn.ravel(),np.repeat(e[f'q{j}']*volume/4,4),minlength=N) for j in range(3)]
    def matrices(v):
        A=sum((v[f'k{j}']*K[j] for j in range(2)),start=K[0]*0)
        b=sum((v[f'q{j}']*Q[j] for j in range(3)),start=np.zeros(N))
        return A,b
    def full(v):
        A,b=matrices(v);u=np.zeros(N)
        u[free]=spsolve(A[free,:][:,free],b[free])
        return A,b,u
    independent_basis={}
    for model in [0,1]:
        B=[];tt=t[t['model']==model];rank=int(m['high_rank'] if model else m['low_rank'])
        for tr in tt:
            _,_,v=full(tr)
            initial=np.linalg.norm(v)
            for repeat in range(2):
                for q in B:v-=np.dot(q,v)*q
            length=np.linalg.norm(v)
            if length>1e-10*initial and len(B)<rank:B.append(v/length)
        assert len(B)==rank,(mid,model,len(B),rank)
        B=np.stack(B,axis=1)
        assert np.max(np.abs(B.T@B-np.eye(rank)))<1e-12
        independent_basis[model]=B
        rank_diagnostics.append(dict(mesh=int(mid),model=model,rank=rank,orthogonality=float(np.max(np.abs(B.T@B-np.eye(rank))))))
        checks+=rank*rank
    train_params={(v['k0'],v['k1'],v['q0'],v['q1'],v['q2']) for v in t}
    for row in h:
        model=int(row['model']);query=int(row['query']);param=tuple(row[k] for k in ('k0','k1','q0','q1','q2'))
        assert param not in train_params
        if row['status']==1:
            assert query==12 and row['residual']==0
            assert not len(fields[(fields['mesh']==mid)&(fields['query']==query)&(fields['model']==model)])
            checks+=3;continue
        assert query<12
        A,b,u=full(row)
        vv=fields[(fields['mesh']==mid)&(fields['query']==query)&(fields['model']==model)]
        assert len(vv)==N
        trial=vv['trial_rise'];native_full=vv['full_rise']
        assert np.max(np.abs(u-native_full))<2e-7
        assert np.all(trial[~free]==0.)
        res=A@trial-b;rn=np.linalg.norm(res[free]);bn=np.linalg.norm(b[free])
        lim=max(1e-12,5e-3*bn)
        assert np.isclose(rn,row['residual'],rtol=2e-6,atol=1e-11),(mid,query,model,rn,row['residual'])
        assert np.isclose(bn,row['rhs'],rtol=1e-12,atol=1e-14)
        assert np.isclose(lim,row['limit'],rtol=1e-12,atol=1e-14)
        assert (row['status']==0)==(rn<=lim)
        generation=b.sum();reaction=-res[~free].sum();balance=generation-reaction;energy=trial@res
        for a,v in [(generation,row['generation']),(reaction,row['outward']),(balance,row['balance']),(energy,row['energy'])]:
            assert abs(a-v)<1e-9,(mid,query,model,a,v)
        B=independent_basis[model]
        ref_rom=B@np.linalg.solve(B.T@(A@B),B.T@b)
        rom_diff=float(np.max(np.abs(ref_rom-trial)))
        assert rom_diff<2e-5,(mid,query,model,rom_diff)
        err=trial-u;abs_err=float(np.max(np.abs(err)))
        den=np.linalg.norm(u);relative=float(np.linalg.norm(err)/den) if den>0 else 0.
        E=float(u@A@u);relE=float(np.sqrt(max(0.,err@A@err)/E)) if E>0 else 0.
        analytical_rms=float('nan');analytical_volume_rms=float('nan')
        if query==0:
            exact=row['q0']*1e5*xyz[:,0]*(.04-xyz[:,0])/(2*row['k0'])
            analytical_rms=float(np.sqrt(np.mean((u-exact)**2)))
            # The slab has exact P1 nodal values on this structured mesh;
            # measure the actual piecewise-linear field error in volume,
            # using independent positive Duffy-Gauss degree-four integration.
            g,w=np.polynomial.legendre.leggauss(4);g=(g+1)/2;w=w/2
            integral=0.
            for a,wa in zip(g,w):
                for b,wb in zip(g,w):
                    for z,wz in zip(g,w):
                        bary=np.array([(1-a)*(1-b)*(1-z),a,(1-a)*b,(1-a)*(1-b)*z])
                        xx=verts[:,:,0]@bary
                        exact_q=row['q0']*1e5*xx*(.04-xx)/(2*row['k0'])
                        approx=u[conn]@bary
                        integral+=np.sum(6*volume*(approx-exact_q)**2)*wa*wb*wz*(1-a)**2*(1-b)
            analytical_volume_rms=float(np.sqrt(integral/volume.sum()))
            checks+=64*len(conn)
        results.append(dict(mesh=int(mid),n=int(m['n']),query=query,model=model,status=int(row['status']),rank=int(row['rank']),residual_relative=rn/bn if bn else 0.,max_full_sparse_difference=float(np.max(np.abs(u-native_full))),max_independent_rom_difference=rom_diff,max_trial_error_K=abs_err,relative_L2_error=relative,relative_energy_error=relE,balance=float(balance),energy_defect=float(energy),analytic_full_rms_K=analytical_rms,analytic_full_volume_rms_K=analytical_volume_rms))
        checks+=2*N+13
for fname,data in [('oracle',results),('basis_oracle',rank_diagnostics)]:
 with (d/(fname+'.csv')).open('w') as f:
    w=csv.DictWriter(f,fieldnames=data[0].keys());w.writeheader();w.writerows(data)
summary={}
for model in (0,1):
    r=[x for x in results if x['model']==model];accepted=[x for x in r if x['status']==0];rejected=[x for x in r if x['status']==2]
    summary[str(model)]=dict(accepted=len(accepted),rejected=len(rejected),max_accepted_error_K=max(x['max_trial_error_K'] for x in accepted),max_accepted_relative_L2=max(x['relative_L2_error'] for x in accepted),max_accepted_relative_energy=max(x['relative_energy_error'] for x in accepted),max_rejected_error_K=max((x['max_trial_error_K'] for x in rejected),default=0))
print(json.dumps(dict(checks=checks,models=summary,max_sparse_difference=max(r['max_full_sparse_difference'] for r in results),max_rom_difference=max(r['max_independent_rom_difference'] for r in results),analytic_mesh=[x for x in results if x['query']==0 and x['model']==1]),indent=2))
