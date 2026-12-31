import pathlib,sys,csv,json,math
import numpy as np
from scipy.linalg import eigh,cholesky
from scipy.sparse import coo_matrix
from scipy.optimize import brentq
d=pathlib.Path(sys.argv[1])
read=lambda n:np.atleast_1d(np.genfromtxt(d/(n+'.csv'),delimiter=',',names=True))
snaps,nodes,cells,fields,pairs,groups,matches=[read(x) for x in ('snapshots','nodes','cells','fields','pairs','groups','matches')]
cache={};errors=[];checks=0
def qr(x,L):
    if not x.shape[1]:return x
    return np.linalg.qr(L.T@x,mode='reduced')[0]
def interval_groups(gap,bound,tol):
    r=sorted((g-b-tol/2,g+b+tol/2,j) for j,(g,b) in enumerate(zip(gap,bound)))
    out=[];end=-np.inf
    for lo,hi,j in r:
        if lo>end:out.append([j]);end=hi
        else:out[-1].append(j);end=max(end,hi)
    return sorted([sorted(g) for g in out],key=lambda g:g[0])
def analytic(delta,core_a,H,pol,clad,k0):
    V=k0*core_a*np.sqrt(delta);eta=(clad*clad+delta)/(clad*clad) if pol else 1.
    def f(g):
        u=V*np.sqrt(1-g);w=V*np.sqrt(g)
        right=eta/(H/core_a-1) if w==0 else eta*w/np.tanh((H/core_a-1)*w)
        return u*np.tan(u)-right
    lo=max(0.,1-(np.pi/(2*V))**2+1e-10)
    return delta*brentq(f,lo,1.) if f(lo)>0 else float('nan')
for s in snaps:
    i=int(s['id']);n=nodes[nodes['id']==i];e=cells[cells['id']==i];f=fields[fields['id']==i]
    xyz=np.column_stack([n['x'],n['y']]);conn=np.column_stack([e[f'n{k}'] for k in range(3)]).astype(int)
    k0=2*np.pi/s['lambda'];v=xyz[conn]*k0
    mat=np.concatenate([np.ones((len(e),3,1)),v],axis=2)
    grad=np.linalg.inv(mat)[:,1:,:].transpose(0,2,1)
    area=np.abs(np.linalg.det(v[:,1:]-v[:,:1]))/2
    mass0=area[:,None,None]*(np.ones((3,3))+np.eye(3))/12
    coeff=1/e['eps'] if s['pol'] else 1/e['mu']
    M=mass0*coeff[:,None,None]
    K=np.einsum('eik,ejk,e->eij',grad,grad,area*coeff)
    ga=e['eps']*e['mu']-s['clad']**2
    Op=M*ga[:,None,None]-K
    def assemble(m):
        return coo_matrix((m.ravel(),(np.repeat(conn,3,axis=1).ravel(),np.tile(conn,(1,3)).ravel())),shape=(len(n),len(n))).tocsr()
    free=n['dirichlet']==0
    sub=lambda m:assemble(m)[free,:][:,free].toarray()
    G=sub(mass0);L=cholesky(G,lower=True)
    A=sub(Op);B=sub(M)
    evals,evecs=eigh(A,B,subset_by_index=[max(0,len(A)-2),len(A)-1]);evals=evals[::-1];evecs=evecs[:,::-1]
    count=int(s['modes'])
    if s['converged']:
       assert count==sum(evals>1e-10), (i,count,evals)
       checks+=1
    F=np.zeros((len(A),count));gap=[];bound=[]
    for j in range(count):
       z=f[f['mode']==j];assert len(z)==len(n)
       assert np.all(z['field'][~free]==0)
       F[:,j]=z['field'][free];gap.append(z['gap'][0]);bound.append(z['bound'][0])
       assert abs(gap[-1]-evals[j])<2e-8, (i,j,gap[-1],evals[j])
       checks+=len(n)+2
    gap=np.array(gap);bound=np.array(bound)
    for g in interval_groups(gap,bound,1e-8):
       Q=qr(F[:,g],L);R=qr(evecs[:,g],L)
       sv=np.linalg.svd(Q.T@R,compute_uv=False)
       assert min(sv)**2>1-1e-6, (i,g,sv)
       checks+=len(g)
    continuum=float('nan')
    if count and (s['kind']==1 or s['n']>=24 or s['param']==1.):
       contrast=max(ga)
       core_a=s['a']*(1 if s['kind'] else s['param'])
       continuum=analytic(contrast,core_a,s['H'],bool(s['pol']),s['clad'],k0)
    errors.append(dict(id=i,kind=int(s['kind']),n=int(s['n']),pol=int(s['pol']),param=float(s['param']),native_count=count,converged=int(s['converged']),max_eigenvalue_difference=float(np.max(np.abs(gap-evals[:count]))) if count else 0.,continuum_first_gap=continuum,first_gap=float(gap[0]) if count else float('nan'),continuum_gap_abs_error=abs(continuum-gap[0]) if count else float('nan')))
    cache[i]=(F,gap,bound,L,bool(s['converged']) and not s['unresolved'])
pair_results=[]
for p in pairs:
    pid=int(p['pair']);F,g,b,L,ok=cache[int(p['previous'])];H,h,c,L2,ok2=cache[int(p['current'])]
    nat=matches[matches['pair']==pid];gs=groups[groups['pair']==pid]
    assert bool(p['resolved'])==(ok and ok2)
    if not(ok and ok2):
       assert not len(nat);continue
    assert np.array_equal(L,L2)
    a=interval_groups(g,b,p['gap_tol']);bb=interval_groups(h,c,p['gap_tol'])
    for side,expected in enumerate((a,bb)):
       z=gs[gs['side']==side]
       actual=[list(z[z['group']==j]['mode'].astype(int)) for j in range(len(expected))]
       assert actual==expected
       checks+=sum(len(v) for v in expected)
    qa=[qr(F[:,j],L) for j in a];qb=[qr(H[:,j],L) for j in bb]
    S=np.full((len(a),len(bb)),-1.);A=np.zeros(len(a),bool);B=np.zeros(len(bb),bool)
    for i,x in enumerate(qa):
       for j,y in enumerate(qb):
          sv=np.linalg.svd(x.T@y,compute_uv=False)**2
          overlap=float(sv.sum())
          if x.shape[1]==y.shape[1]:
             S[i,j]=np.clip(overlap-(len(sv)-1),0,1)
             assert S[i,j]<=min(sv)+1e-12
          elif overlap>=p['min_overlap']:A[i]=True;B[j]=True
          checks+=len(sv)+1
    wanted=[]
    for i in range(len(a)):
       if not len(bb) or A[i]:continue
       j=int(np.argmax(S[i]));v=S[i,j]
       f2=max(np.delete(S[i],j),default=-1.);back=int(np.argmax(S[:,j]));b2=max(np.delete(S[:,j],i),default=-1.)
       if not B[j] and v>=p['min_overlap'] and v-f2>p['margin'] and back==i and v-b2>p['margin']:wanted.append((i,j,v))
    assert len(wanted)==len(nat)==p['matches']
    for w,row in zip(wanted,nat):
       assert tuple(w[:2])==(int(row['previous_group']),int(row['current_group']))
       assert abs(w[2]-row['score'])<2e-10
       checks+=3
    assert len(a)-len(wanted)==p['unmatched_prev'] and len(bb)-len(wanted)==p['unmatched_current']
    pair_results.append(dict(pair=pid,previous=int(p['previous']),current=int(p['current']),prev_groups=len(a),curr_groups=len(bb),matches=len(wanted),unmatched_prev=int(p['unmatched_prev']),unmatched_current=int(p['unmatched_current']),scores=';'.join(str(m[2]) for m in wanted)))
    checks+=4
for name,out in [('eigen_oracle',errors),('tracking_oracle',pair_results)]:
 with (d/(name+'.csv')).open('w') as f:
    w=csv.DictWriter(f,fieldnames=out[0].keys());w.writeheader();w.writerows(out)
print(json.dumps(dict(snapshots=len(snaps),pairs=len(pairs),checks=checks,native_modes=int(snaps['modes'].sum()),converged=int(snaps['converged'].sum()),unresolved_pairs=int(sum(not r['resolved'] for r in pairs)),matched_groups=int(pairs['matches'].sum()),unmatched_previous=int(pairs['unmatched_prev'].sum()),max_eigen_difference=max(e['max_eigenvalue_difference'] for e in errors),single_slab_refinement=[e for e in errors if e['kind']==0 and e['param']==1.],crossing_pairs=[r for r in pair_results if r['prev_groups']==1 or r['curr_groups']==1][:10]),indent=2))
