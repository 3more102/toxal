import csv, pathlib, sys, json
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve
root=pathlib.Path(sys.argv[1])
cases=np.genfromtxt(root/'cases.csv',delimiter=',',names=True)
nodes=np.genfromtxt(root/'nodes.csv',delimiter=',',names=True)
cells=np.genfromtxt(root/'cells.csv',delimiter=',',names=True)
results=[]
checks=0
for c in cases:
    n=nodes[nodes['id']==c['id']]; e=cells[cells['id']==c['id']]
    xyz=np.column_stack([n[x] for x in ('x','y','z')])
    conn=np.column_stack([e[f'n{i}'] for i in range(4)]).astype(int)
    sig=e['sigma']; k=e['k']; base=e['base']; x=xyz[:,0]; N=len(n)
    verts=xyz[conn]
    mat=np.concatenate([np.ones((len(e),4,1)),verts],axis=2)
    grad=np.linalg.inv(mat)[:,1:,:].transpose(0,2,1)
    volume=np.abs(np.linalg.det(verts[:,1:]-verts[:,:1]))/6
    stiffness=np.einsum('eik,ejk,e->eij',grad,grad,volume)
    rows=np.repeat(conn,4,axis=1).ravel()
    cols=np.tile(conn,(1,4)).ravel()
    def assemble(coeff):
        return coo_matrix(((coeff[:,None,None]*stiffness).ravel(),(rows,cols)),shape=(N,N)).tocsr()
    fixed=(x==0)|(x==1)
    free=~fixed
    def solve(coeff,load,bound):
        A=assemble(coeff); out=bound.copy()
        if np.any(free):
            out[free]=spsolve(A[free,:][:,free],load[free]-A[free,:][:,fixed]@out[fixed])
        return out
    V=solve(sig,np.zeros(N),c['v']*x)
    F=np.einsum('ei,eik->ek',V[conn],grad)
    q=sig*np.sum(F**2,axis=1)
    load=np.bincount(conn.ravel(),np.repeat((base+q)*volume/4,4),minlength=N)
    T=solve(k,load,np.full(N,300.))
    J=c['v']/(.5+.5/c['ratio'])
    va=J*np.where(x<=.5,x,.5+(x-.5)/c['ratio'])
    ql=J**2+.1; qr=J**2/c['ratio']+.3
    analyticq=np.where(verts[:,:,0].mean(axis=1)<.5,ql-.1,qr-.3)
    C=(ql*.125/1.5+ql*.25/4+qr*.125/4)/(.5/1.5+.5/4)
    d=np.maximum(0,x-.5)
    Ta=300+np.where(x<=.5,(C*x-ql*x*x/2)/1.5,
        (C*.5-ql*.125)/1.5+((C-ql*.5)*d-qr*d*d/2)/4)
    mapped=e['mapped']
    assert np.array_equal(mapped,e['index'])
    assert len(np.unique(n['thermal_index']))==N and len(np.unique(e['thermal_index']))==len(e)
    assert np.allclose(e['combined'],e['base']+e['joule'],rtol=1e-14,atol=1e-14)
    assert np.allclose(n['V'],V,rtol=1e-9,atol=2e-9)
    assert np.allclose(n['T'],T,rtol=0,atol=3e-7)
    assert np.allclose(e['joule'],q,rtol=1e-8,atol=2e-8)
    assert np.allclose(n['V'],va,rtol=1e-9,atol=2e-9)
    assert np.allclose(e['joule'],analyticq,rtol=1e-8,atol=2e-8)
    assert abs(c['joule']-J*c['v']*.25)<1e-8
    assert abs(c['heat']-(J*c['v']*.25+.05))<1e-8
    assert abs(c['balance'])<5e-7
    checks+=3*N+4*len(e)+5
    results.append(dict(id=int(c['id']),n=int(c['n']),v=float(c['v']),ratio=float(c['ratio']),seed=int(c['seed']),
      numerical_V_error=float(np.max(np.abs(n['V']-V))),numerical_T_error=float(np.max(np.abs(n['T']-T))),
      analytical_T_rms=float(np.sqrt(np.mean((n['T']-Ta)**2))),analytical_T_max=float(np.max(np.abs(n['T']-Ta))),
      numerical_q_error=float(np.max(np.abs(e['joule']-q))),analytic_q_error=float(np.max(np.abs(e['joule']-analyticq))),balance=float(c['balance'])))
with (root/'oracle.csv').open('w') as f:
    w=csv.DictWriter(f,fieldnames=results[0].keys());w.writeheader();w.writerows(results)
print(json.dumps(dict(cases=len(cases),checks=checks,max_V=max(r['numerical_V_error'] for r in results),
  max_T=max(r['numerical_T_error'] for r in results),max_q=max(r['numerical_q_error'] for r in results),
  max_balance=max(abs(r['balance']) for r in results),mesh_study=[r for r in results if r['v']==4 and r['ratio']==4 and r['seed']==47]),indent=2))
