import os
for k in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):os.environ[k]='1'
import csv,sys,collections
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve
data=collections.defaultdict(lambda:collections.defaultdict(list))
for r in csv.reader(open(sys.argv[1])):data[int(r[1])][r[0]].append(r[2:])
def csr(g,n):
    a=np.array(g['A'],float)
    return coo_matrix((a[:,2],(a[:,0].astype(int),a[:,1].astype(int))),shape=(n,n)).tocsr(),a
def cluster(A,cap,ratio):
    w=-A.copy();np.fill_diagonal(w,0);strong=np.max(w,axis=1);left=set(range(len(A)));blocks=[]
    while left:
        seed=min(left);cluster=[seed];left.remove(seed)
        while len(cluster)<cap:
            options=[(w[i,j],j) for i in cluster for j in left if w[i,j]>0 and (ratio is None or w[i,j]>=ratio*max(strong[i],strong[j]))]
            if not options:break
            weight,j=max(options,key=lambda a:(a[0],-a[1]));left.remove(j);cluster.append(j)
        blocks.append(cluster)
    return blocks
def setup(A,maxlevels):
    levels=[]
    for k in range(maxlevels):
        if len(A)<=2:levels.append((A,None,None));break
        blocks=cluster(A,5,.25);P=None
        if k+1<maxlevels:
            aggregate=cluster(A,4,None)
            if len(aggregate)<len(A):
                P=np.zeros((len(A),len(aggregate)))
                for j,g in enumerate(aggregate):P[g,j]=1
        levels.append((A,blocks,P))
        if P is None:break
        A=P.T@A@P
    return levels
def inverse_action(levels,k,rhs):
    A,blocks,P=levels[k]
    if blocks is None:return np.linalg.solve(A,rhs)
    z=np.zeros(len(A))
    def sweep(order):
        for ids in order:
            other=np.setdiff1d(np.arange(len(A)),ids)
            z[ids]=np.linalg.solve(A[np.ix_(ids,ids)],rhs[ids]-A[np.ix_(ids,other)]@z[other])
    sweep(blocks)
    if P is not None:z+=P@inverse_action(levels,k+1,P.T@(rhs-A@z))
    sweep(blocks[::-1]);return z
rows=[];max_resid_delta=0.;inverse_err=0.;min_inv=np.inf;solves=0;wins=losses=0
for i,g in sorted(data.items()):
    if 'Q' in g:
        n,levels,perm=map(int,g['Q'][0]);A,_=csr(g,n);A=A.toarray();L=setup(A,levels);B=np.array(g['B'],float)
        native=np.zeros((n,n));native[B[:,0].astype(int),B[:,1].astype(int)]=B[:,2]
        ref=np.column_stack([inverse_action(L,0,np.eye(n)[:,j]) for j in range(n)])
        err=np.max(abs(native-ref))/max(np.max(abs(ref)),1e-300)
        sym=np.max(abs(native-native.T))/max(np.max(abs(native)),1e-300)
        eig=np.linalg.eigvalsh((native+native.T)/2);assert err<2e-9 and sym<1e-10 and min(eig)>0,(i,err,sym,min(eig))
        inverse_err=max(inverse_err,err);min_inv=min(min_inv,min(eig));print('inverse',i,'relative error',err,'symmetry',sym,'minimum eigenvalue',min(eig))
        continue
    n,power,rot,perm,mixed,block=map(int,g['R'][0]);N=n*n;A,tr=csr(g,N);x=np.array(g['X'],float);true=x[:,1];b=x[:,2];reference=spsolve(A,b);normb=np.linalg.norm(b);refnorm=np.linalg.norm(reference)
    ij=tr[:,:2].astype(int);av=tr[:,2].astype(np.longdouble);B=b.astype(np.longdouble)
    S=np.array(g['S'],float);L=np.array(g['L'],int)
    assert np.array_equal(L[L[:,0]==0,2:4],L[L[:,0]==1,2:4])
    assert np.all(L[L[:,0]==1,6]<=L[L[:,0]==1,2]*block)
    vals=[]
    for k in range(4):
        v=x[:,3+k];actual=np.zeros(N,dtype=np.longdouble);np.add.at(actual,ij[:,0],av*v[ij[:,1]].astype(np.longdouble))
        residual=float(np.sqrt(np.sum((actual-B)**2,dtype=np.longdouble)))
        reported=S[k,3];delta=abs(residual-reported)/max(normb,1e-300);max_resid_delta=max(max_resid_delta,delta)
        assert delta<1e-12,(i,k,delta)
        if S[k,1]:assert residual<=1.001*max(1e-13,1e-9*normb)
        err=float(np.linalg.norm(v-reference)/max(refnorm,1e-300));vals.append((int(S[k,1]),int(S[k,2]),residual/normb,err))
    # Direct solve itself may be ill-conditioned; report rather than hiding field error.
    ref_manufactured=float(np.linalg.norm(reference-true)/np.linalg.norm(true))
    solves+=1
    wins+=vals[1][1]<vals[0][1];losses+=vals[1][1]>vals[0][1]
    rows.append([i,n,power,rot,perm,mixed,block,ref_manufactured,*sum([list(v) for v in vals],[])])
with open(sys.argv[2],'w') as f:
    w=csv.writer(f);h=['id','n','power','rotate','perm','mixed','block','reference_manufactured_relative'];h.extend([k+'_'+v for k in ['point','block','point50','block50'] for v in ['converged','iterations','relative_residual','field_relative_error']]);w.writerow(h);w.writerows(rows)
print('direct solves',solves,'inverse matrices',len(data)-solves,'max residual reconstruction',max_resid_delta,'max inverse relative error',inverse_err,'minimum inverse eig',min_inv,'iteration wins/losses',wins,losses)
for r in rows:print(r)
