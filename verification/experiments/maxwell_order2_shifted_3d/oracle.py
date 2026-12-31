import os
for k in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):os.environ[k]='1'
import csv,sys,collections
import numpy as np
from scipy.sparse import coo_matrix,block_diag,diags
from scipy.sparse.linalg import spsolve
rows=[]
def matrix(g,key,n):
    a=np.array(g[key],dtype=float)
    return coo_matrix((a[:,2],(a[:,0].astype(int),a[:,1].astype(int))),shape=(n,n)).tocsr()
def delta(a,b):
    e=(a-b).tocoo();return max(abs(e.data),default=0.)
def check(cid,g):
    h=g['R'][0];mesh_n,n=int(h[0]),int(h[1]);alpha=float(h[2]);hetero=int(h[3]);ni_d,ni_b=map(int,h[4:6]);K=matrix(g,'K',n);M=matrix(g,'M',n);A=K+alpha*M
    D=matrix(g,'D',n);B=matrix(g,'B',n)
    blocks=[]
    for i in range(0,n,2):
        local=A[i:i+2,i:i+2].toarray()
        blocks.append(np.linalg.inv(np.linalg.cholesky(local).T))
    T=block_diag(blocks,format='csr')
    d=diags(1/np.sqrt(A.diagonal()),format='csr')
    expect_d=d@A@d;expect_b=T.T@A@T
    de,be=delta(D,expect_d),delta(B,expect_b)
    assert de<3e-13 and be<3e-13,(cid,de,be)
    native=np.array(g['T'],float)[:,1:]
    exact=np.array([[b[0,0],b[0,1],b[1,1]] for b in blocks])
    te=np.max(abs(native-exact)/np.maximum(1,abs(exact)));assert te<1e-13
    q=np.array(g['X'],float)
    x,b,xd,xb=q[:,1:].T
    rhs=A@x
    assert np.linalg.norm(rhs-b)/np.linalg.norm(b)<1e-13
    reference=spsolve(A,b)
    fde=np.linalg.norm(xd-reference)/np.linalg.norm(reference);fbe=np.linalg.norm(xb-reference)/np.linalg.norm(reference)
    rd=np.linalg.norm(A@xd-b)/np.linalg.norm(b);rb=np.linalg.norm(A@xb-b)/np.linalg.norm(b)
    assert rd<1e-9 and rb<1e-9
    assert max(fde,fbe)<1e-4
    cd=cb=0
    if n<=196:
        evd=np.linalg.eigvalsh(expect_d.toarray());evb=np.linalg.eigvalsh(expect_b.toarray())
        assert min(evd)>0 and min(evb)>0
        cd=evd[-1]/evd[0];cb=evb[-1]/evb[0]
    rows.append([cid,mesh_n,n,alpha,hetero,ni_d,ni_b,de,be,te,fde,fbe,rd,rb,cd,cb,len(g['K'])+len(g['M'])+len(g['D'])+len(g['B'])])
for r in csv.reader(open(sys.argv[1])):
    i=int(r[1])
    if not rows and 'g' not in globals():cid=i;g=collections.defaultdict(list)
    if i!=cid:
        check(cid,g);cid=i;g=collections.defaultdict(list)
    g[r[0]].append(r[2:])
check(cid,g)
with open(sys.argv[2],'w') as f:
    w=csv.writer(f);w.writerow(['case','mesh_n','dofs','alpha','hetero','scalar_iters','block_iters','scalar_congruence_max','block_congruence_max','factor_relative_max','scalar_field_relative_error','block_field_relative_error','scalar_residual','block_residual','scalar_cond','block_cond','matrix_entries']);w.writerows(rows)
print('cases',len(rows),'sparse direct solves',len(rows),'matrix entry records',sum(r[-1] for r in rows),'max congruence',max(max(r[7:9]) for r in rows),'max field',max(max(r[10:12]) for r in rows),'max residual',max(max(r[12:14]) for r in rows))
print('block iteration wins',sum(r[6]<r[5] for r in rows),'losses',sum(r[6]>r[5] for r in rows),'ties',sum(r[6]==r[5] for r in rows))
for r in rows:print(r[:7])
