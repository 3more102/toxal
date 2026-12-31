import csv,pathlib,sys,json,math
from fractions import Fraction as F
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import splu,eigsh,LinearOperator
d=pathlib.Path(sys.argv[1])
read=lambda f:np.atleast_1d(np.genfromtxt(d/(f+'.csv'),delimiter=',',names=True))
meshes,nodes,cells,coeff,fields,cert=[read(x) for x in ('meshes','nodes','cells','coefficients','fields','certificates')]
results=[];checks=0;exact_checks=0
def frac(v):return F.from_float(float(v))
def exact_delta(a,b):return [x-y for x,y in zip(a,b)]
def cross(a,b):return [a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]]
def dot(a,b):return sum((x*y for x,y in zip(a,b)),F(0))
def exact_residual_squared(xyz,conn,k,q,trial,free):
    X=[[frac(a) for a in p] for p in xyz];u=[frac(v) for v in trial];r=[F(0) for _ in X]
    for e,t in enumerate(conn):
        a,b,c=[exact_delta(X[t[j]],X[t[0]]) for j in (1,2,3)]
        det=dot(a,cross(b,c));vol=abs(det)/6
        g=[[v/det for v in w] for w in (cross(b,c),cross(c,a),cross(a,b))]
        g=[[-sum(row) for row in zip(*g)]]+g
        grad=[sum(u[t[j]]*g[j][k] for j in range(4)) for k in range(3)]
        for i,j in enumerate(t):r[j]+=frac(k[e])*vol*dot(g[i],grad)-frac(q[e])*vol/4
    return sum((v*v for v,a in zip(r,free) if a),F(0))

for m in meshes:
    mid=int(m['mesh']);n=nodes[nodes['mesh']==mid];e=cells[cells['mesh']==mid];N=len(n);free=n['fixed']==0
    xyz=np.column_stack([n[k] for k in ('x','y','z')]);conn=np.column_stack([e[f'n{k}'] for k in range(4)]).astype(int)
    verts=xyz[conn];mat=np.concatenate([np.ones((len(e),4,1)),verts],axis=2)
    g=np.linalg.inv(mat)[:,1:,:].transpose(0,2,1);V=np.abs(np.linalg.det(verts[:,1:]-verts[:,:1]))/6
    stiffness=np.einsum('eik,ejk,e->eij',g,g,V)
    rows=np.repeat(conn,4,axis=1).ravel();cols=np.tile(conn,(1,4)).ravel()
    for query in range(12):
        p=coeff[(coeff['mesh']==mid)&(coeff['query']==query)];k=p['k'];q=p['q']
        assert len(k)==len(e)
        A=coo_matrix(((stiffness*k[:,None,None]).ravel(),(rows,cols)),shape=(N,N)).tocsr()
        b=np.bincount(conn.ravel(),np.repeat(q*V/4,4),minlength=N)
        sub=A[free,:][:,free].tocsc();factor=splu(sub);uf=np.zeros(N);uf[free]=factor.solve(b[free])
        inv=LinearOperator(sub.shape,matvec=factor.solve,dtype=float)
        lam=float(eigsh(sub,k=1,sigma=0,which='LM',OPinv=inv,tol=1e-10,v0=np.ones(sub.shape[0]),return_eigenvectors=False)[0])
        for model in (0,1):
            z=cert[(cert['mesh']==mid)&(cert['query']==query)&(cert['model']==model)][0]
            f=fields[(fields['mesh']==mid)&(fields['query']==query)&(fields['model']==model)]
            trial=f['trial_rise'];native=f['full_rise'];assert len(trial)==N
            assert np.max(np.abs(native-uf))<2e-7
            assert z['status']!=2,(mid,query,model)
            lb=float(z['lambda_lower']);rho=float(z['rho_upper']);l2=float(z['l2_upper']);energy=float(z['energy_upper'])
            assert 0<lb<=lam
            diff=uf-trial;actual_l2=float(np.linalg.norm(diff));actual_energy=float(np.sqrt(max(0.,diff@A@diff)))
            actual_residual=float(np.linalg.norm((A@trial-b)[free]))
            # Sparse reference itself has finite rounding; intervals provide the
            # rigorous proof in the C++ API, this is independent validation.
            assert actual_l2<=l2+1e-8
            assert actual_energy<=energy+1e-9
            assert actual_residual<=rho+1e-12
            assert bool(z['status']==0)==(l2<=z['tolerance'])
            exact=False
            if mid==0 and query in (0,1,4,10):
                # Exact rational residual of the mathematical P1 operator
                # at binary64 coordinates, rounded cell coefficients and
                # rounded trial. Compare squared quantities, no sqrt rounding.
                rational=exact_residual_squared(xyz,conn,k,q,trial,free)
                assert frac(rho)**2>=rational,(mid,query,model,rho,float(rational))
                exact=True;exact_checks+=1
            results.append(dict(mesh=mid,query=query,model=model,status=int(z['status']),actual_sparse_lambda=lam,certified_lambda_lower=lb,lambda_lower_ratio=lb/lam,measured_l2_error=actual_l2,l2_bound=l2,measured_energy_error=actual_energy,energy_bound=energy,measured_residual=actual_residual,residual_bound=rho,exact_rational_residual_checked=int(exact)))
            checks+=N+7
with (d/'certificate_oracle.csv').open('w') as f:
 w=csv.DictWriter(f,fieldnames=results[0].keys());w.writeheader();w.writerows(results)
print(json.dumps(dict(cases=len(results),checks=checks,exact_rational_residuals=exact_checks,certified_under_tolerance=sum(r['status']==0 for r in results),certified_above_tolerance=sum(r['status']==1 for r in results),min_lambda_bound_ratio=min(r['lambda_lower_ratio'] for r in results),max_lambda_bound_ratio=max(r['lambda_lower_ratio'] for r in results),high_max_bound=max(r['l2_bound'] for r in results if r['model']==1),low_max_bound=max(r['l2_bound'] for r in results if r['model']==0),high_max_measured_error=max(r['measured_l2_error'] for r in results if r['model']==1)),indent=2))
