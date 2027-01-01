"""Independent exact tetrahedral polynomial assembly + SciPy sparse time steps."""
import csv
import math
import sys
from collections import defaultdict
from fractions import Fraction as F
from pathlib import Path
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve

p=Path(sys.argv[1])
def rows(name):return list(csv.DictReader((p/name).open()))
def f(x):return F(float(x))
def invert(a):
    n=len(a);b=[list(r)+[F(i==j) for j in range(n)] for i,r in enumerate(a)]
    for k in range(n):
        z=next(i for i in range(k,n) if b[i][k]);b[k],b[z]=b[z],b[k]
        v=b[k][k];b[k]=[x/v for x in b[k]]
        for i in range(n):
            if i!=k:
                v=b[i][k];b[i]=[x-v*y for x,y in zip(b[i],b[k])]
    return [r[n:] for r in b]
def det(a):
    return sum(a[0][i]*(a[1][(i+1)%3]*a[2][(i+2)%3]-a[1][(i+2)%3]*a[2][(i+1)%3]) for i in range(3))
def moment(indices,jac):
    powers=[indices.count(i) for i in range(4)]
    return jac*F(math.prod(math.factorial(q) for q in powers),math.factorial(3+len(indices)))
def sparse(d,n):
    ij=list(d)
    return coo_matrix(([float(d[k]) for k in ij],([i for i,j in ij],[j for i,j in ij])),shape=(n,n)).tocsr()
node_rows=rows('nodes.csv');cell_rows=rows('cells.csv');mrows=rows('mass.csv');krows=rows('stiffness.csv')
field=rows('field.csv');ledger=rows('ledger.csv')
count_m=count_k=count_t=count_l=count_exact=0
max_m=max_k=max_t=max_l=max_exact=0.
with (p/'reference_summary.csv').open('w') as dest:
    w=csv.writer(dest,lineterminator='\n')
    w.writerow(['n','tetrahedra','nodes','max_mass_error','max_stiffness_error','max_temperature_error','max_ledger_error','mean_vs_affine_final_max_difference'])
    for n in (1,2,4):
        nr=[r for r in node_rows if int(r['n'])==n]
        cr=[r for r in cell_rows if int(r['n'])==n]
        xyz=[[f(r[k]) for k in ('x','y','z')] for r in nr];N=len(xyz)
        initial=np.array([float(r['initial']) for r in nr])
        M=defaultdict(F);A=defaultdict(F);K=defaultdict(F);Q=[F(0)]*N
        for r in cr:
            ids=[int(r[f'i{i}']) for i in range(4)]
            c=[f(r[f'c{i}']) for i in range(4)]
            q=f(r['q']);k=f(r['k'])
            J=[[xyz[ids[j]][d]-xyz[ids[0]][d] for j in range(1,4)] for d in range(3)]
            jac=abs(det(J));inv=invert(J);g=[[ -sum(inv[i][d] for i in range(3)) for d in range(3)],*inv]
            for i in range(4):
                Q[ids[i]]+=q*moment([i],jac)
                for j in range(4):
                    key=(ids[i],ids[j]);M[key]+=sum(c[l]*moment([i,j,l],jac) for l in range(4))
                    A[key]+=sum(c)/4*moment([i,j],jac)
                    K[key]+=k*jac/6*sum(g[i][d]*g[j][d] for d in range(3))
        em=ek=et=el=0.
        for native,expected,name in ((mrows,M,'mass'),(krows,K,'stiffness')):
            actual={(int(r['i']),int(r['j'])):float(r['value']) for r in native if int(r['n'])==n}
            for key in set(actual)|set(expected):
                error=abs(actual.get(key,0.)-float(expected.get(key,0)))
                assert error<2e-13,(n,name,key,error)
                if name=='mass':em=max(em,error);count_m+=1
                else:ek=max(ek,error);count_k+=1
        kk=sparse(K,N);qq=np.array([float(x) for x in Q]);dt=.125
        final={}
        for mode,mat in [('affine',M),('mean',A)]:
            mm=sparse(mat,N)
            for scheme in ('BE','CN'):
                theta=1 if scheme=='BE' else .5
                u=initial.copy()
                if n==1:
                    t=F(theta);h=F(dt)
                    left=[[mat[i,j]+t*h*K[i,j] for j in range(N)] for i in range(N)]
                    right=[[mat[i,j]-(1-t)*h*K[i,j] for j in range(N)] for i in range(N)]
                    invleft=invert(left)
                    exact_state=[f(r['initial']) for r in nr]
                for step in range(4):
                    if step:
                        u=spsolve(mm+theta*dt*kk,(mm-(1-theta)*dt*kk)@u+dt*qq)
                        if n==1:
                            rhs=[sum(right[i][j]*exact_state[j] for j in range(N))+h*Q[i] for i in range(N)]
                            exact_state=[sum(invleft[i][j]*rhs[j] for j in range(N)) for i in range(N)]
                            err=max(abs(float(v)-float(w)) for v,w in zip(exact_state,u))
                            assert err<3e-12
                            max_exact=max(max_exact,err);count_exact+=N
                    actual=np.array([float(r['temperature']) for r in field if int(r['n'])==n and r['mode']==mode and r['scheme']==scheme and int(r['step'])==step])
                    error=float(np.max(np.abs(actual-u)))
                    assert error<3e-10,(n,mode,scheme,step,error)
                    et=max(et,error);count_t+=N
                    if step:
                        rr=next(r for r in ledger if int(r['n'])==n and r['mode']==mode and r['scheme']==scheme and int(r['step'])==step)
                        for got,exp in [(float(rr['heat']),sum(mm@u)),(float(rr['source']),dt*sum(qq)),(float(rr['balance']),0.)]:
                            err=abs(got-exp);assert err<3e-10,(n,mode,scheme,step,err);el=max(el,err);count_l+=1
                final[mode,scheme]=u
        difference=max(float(np.max(np.abs(final['affine',s]-final['mean',s]))) for s in ('BE','CN'))
        assert difference>1e-5
        w.writerow([n,len(cr),N,em,ek,et,el,difference])
        max_m=max(max_m,em);max_k=max(max_k,ek);max_t=max(max_t,et);max_l=max(max_l,el)
(p/'summary.txt').write_text(f'Mass {count_m} max {max_m:.6e}; stiffness {count_k} max {max_k:.6e}; temperature {count_t} max {max_t:.6e}; ledger {count_l} max {max_l:.6e}; exact small-step {count_exact} max {max_exact:.6e}\n')
print((p/'summary.txt').read_text(),end='')
