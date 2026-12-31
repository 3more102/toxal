import csv, pathlib, sys, json
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve
d=pathlib.Path(sys.argv[1])
cases=np.genfromtxt(d/'cases.csv',delimiter=',',names=True)
nodes=np.genfromtxt(d/'nodes.csv',delimiter=',',names=True)
cells=np.genfromtxt(d/'cells.csv',delimiter=',',names=True)
history=np.genfromtxt(d/'history.csv',delimiter=',',names=True)
results=[]; first={}; checks=0
for c in cases:
    n=nodes[nodes['id']==c['id']]; e=cells[cells['id']==c['id']]
    xyz=np.column_stack([n[k] for k in ('x','y','z')])
    conn=np.column_stack([e[f'n{i}'] for i in range(4)]).astype(int)
    verts=xyz[conn]; k=e['k']; f=e['f']; M=len(e);N=len(n)
    mat=np.concatenate([np.ones((M,4,1)),verts],axis=2)
    grad=np.linalg.inv(mat)[:,1:,:].transpose(0,2,1)
    volume=np.abs(np.linalg.det(verts[:,1:]-verts[:,:1]))/6
    S=np.einsum('eik,ejk,e->eij',grad,grad,volume*k)
    rows=np.repeat(conn,4,axis=1).ravel(); cols=np.tile(conn,(1,4)).ravel()
    A=coo_matrix((S.ravel(),(rows,cols)),shape=(N,N)).tocsr()
    rhs=np.bincount(conn.ravel(),np.repeat(f*volume/4,4),minlength=N)
    x=xyz[:,0]; free=(x!=0)&(x!=1); u=np.zeros(N)
    if np.any(free):u[free]=spsolve(A[free,:][:,free],rhs[free])
    assert np.allclose(u,n['u'],rtol=1e-8,atol=5e-8)
    uh=n['u']; gu=np.einsum('ei,eij->ej',uh[conn],grad);q=-k[:,None]*gu
    xm=verts[:,:,0].mean(axis=1); x2=(verts[:,:,0].sum(axis=1)**2+(verts[:,:,0]**2).sum(axis=1))/20
    a=1-gu[:,0]
    energy=np.sqrt(np.sum(k*volume*(a*a-4*a*xm+4*x2+gu[:,1]**2+gu[:,2]**2)))
    hk=np.max(np.linalg.norm(verts[:,:,None,:]-verts[:,None,:,:],axis=3),axis=(1,2))
    w=bool(c['weighted'])
    c2=hk**2*volume*f**2/(k if w else 1)
    # Independent topology grouping. Every triangle occurs once or twice.
    fc=np.concatenate([np.sort(conn[:,[i for i in range(4) if i!=j]],axis=1) for j in range(4)])
    owner=np.tile(np.arange(M),4); opposite=np.concatenate([conn[:,j] for j in range(4)])
    order=np.lexsort((fc[:,2],fc[:,1],fc[:,0])); fc=fc[order];owner=owner[order];opposite=opposite[order]
    ends=np.r_[np.flatnonzero(np.any(fc[1:]!=fc[:-1],axis=1))+1,len(fc)]
    starts=np.r_[0,ends[:-1]];cnt=ends-starts
    assert np.all((cnt==1)|(cnt==2))
    facepts=xyz[fc[starts]]; o=owner[starts]
    cross=np.cross(facepts[:,1]-facepts[:,0],facepts[:,2]-facepts[:,0])
    norm=np.linalg.norm(cross,axis=1);area=norm/2
    normal=cross/norm[:,None]
    orient=np.einsum('ij,ij->i',normal,xyz[opposite[starts]]-facepts[:,0])>0;normal[orient]*=-1
    hf=np.max(np.linalg.norm(facepts[:,:,None,:]-facepts[:,None,:,:],axis=3),axis=(1,2))
    internal=cnt==2
    p=owner[starts[internal]+1];oi=o[internal]
    jump=np.einsum('ij,ij->i',q[oi]-q[p],normal[internal])
    j2=hf[internal]*area[internal]*jump**2/(np.maximum(k[oi],k[p]) if w else 1)
    face2=np.bincount(oi,j2/2,minlength=M)+np.bincount(p,j2/2,minlength=M)
    boundary=(cnt==1)&~np.all(facepts[:,:,0]==0,axis=1)&~np.all(facepts[:,:,0]==1,axis=1)
    ob=o[boundary];fl=np.einsum('ij,ij->i',q[ob],normal[boundary])
    b2=np.bincount(ob,hf[boundary]*area[boundary]*fl**2/(k[ob] if w else 1),minlength=M)
    eta=np.sqrt(c2+face2+b2)
    # Flux-jump near-zero arithmetic residuals scale with k; absolute tolerance
    # here is small compared with meaningful flux on the synthetic path.
    for ref,actual in [(np.sqrt(c2),e['eta_cell']),(np.sqrt(face2),e['eta_face']),(np.sqrt(b2),e['eta_boundary']),(eta,e['eta_total'])]:
        assert np.allclose(ref,actual,rtol=5e-9,atol=2e-8), (c['id'],np.max(np.abs(ref-actual)))
    et=np.linalg.norm(eta)
    assert np.isclose(et,c['final'],rtol=2e-10,atol=1e-8)
    key=tuple(c[k] for k in ['n','graded','scale','contrast','weighted'])
    if not c['adaptive']:first[key]=(et,eta.copy(),energy)
    else:
        ini,ind,err=first[key]
        assert np.isclose(ini,c['initial'],rtol=2e-10,atol=1e-8)
        h=history[history['id']==c['id']]
        vals=np.sort(ind**2)[::-1];expected=np.searchsorted(np.cumsum(vals),.5*vals.sum())+1
        # Exact ties at the Dörfler target may differ by one due to rounding.
        assert abs(expected-h[0]['marked'])<=1
        assert int(h[-1]['refined_elements'])==M
        assert bool(c['converged'])==(c['final']<=c['target'])
        checks+=4
    checks+=N+4*M+1
    results.append(dict(id=int(c['id']),adaptive=int(c['adaptive']),n=int(c['n']),graded=int(c['graded']),scale=float(c['scale']),contrast=float(c['contrast']),weighted=int(c['weighted']),elements=M,nodes=N,eta=float(et),energy_error=float(energy),effectivity=float(et/energy),max_sparse_difference=float(np.max(np.abs(u-uh))),marked=int(c['marked']),cycles=int(c['cycles'])))
with (d/'oracle.csv').open('w') as f:
    out=csv.DictWriter(f,fieldnames=results[0].keys());out.writeheader();out.writerows(results)
# Check global scaling across c=1e-2,1,1e2 for each mesh/contrast/formulation.
lookup={(r['adaptive'],r['n'],r['graded'],r['scale'],r['contrast'],r['weighted']):r for r in results}
ratios={0:[],1:[]}
for n in (2,4,8):
  for grade in (0,1):
    for contrast in (1,16,256):
      for w in (0,1):
       a=lookup[0,n,grade,.01,contrast,w];b=lookup[0,n,grade,100.,contrast,w]
       r=b['effectivity']/a['effectivity'];ratios[w].append(r)
       assert abs(r-(1 if w else 100)) < 1e-6
       checks+=1
print(json.dumps(dict(cases=len(results),checks=checks,max_sparse_difference=max(r['max_sparse_difference'] for r in results),effectivity_scale_ratio_raw=[min(ratios[0]),max(ratios[0])],effectivity_scale_ratio_energy=[min(ratios[1]),max(ratios[1])],representative=[r for r in results if r['scale']==1 and r['contrast']==256 and r['graded']==0 and (r['n'] in (2,4,8))]),indent=2))
