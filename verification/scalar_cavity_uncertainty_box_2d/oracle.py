"""Versioned independent P1 matrix and full Cartesian parameter grid gate."""
import csv, sys, itertools, math
from collections import defaultdict
import numpy as np
from scipy.linalg import eigh
from scipy.sparse import csr_matrix
from scipy.sparse.linalg import eigsh
def mesh(n):
    ny=n*2//3
    xy=np.array([(i/n,2*j/(3*ny)) for j in range(ny+1) for i in range(n+1)])
    K=np.zeros((len(xy),len(xy)));G=np.zeros((3,len(xy),len(xy)));areas=np.zeros(3)
    for j in range(ny):
        for i in range(n):
            a=j*(n+1)+i
            for ids in ([a,a+1,a+n+2],[a,a+n+2,a+n+1]):
                B=np.c_[np.ones(3),xy[ids]]
                A=abs(np.linalg.det(B))/2
                grad=np.linalg.inv(B)[1:]
                g=min(2,int(np.mean(xy[ids,0])*3))
                K[np.ix_(ids,ids)]+=A*grad.T@grad
                G[g][np.ix_(ids,ids)]+=A*(np.ones((3,3))+np.eye(3))/12
                areas[g]+=A
    free=np.array([j*(n+1)+i for j in range(1,ny) for i in range(1,n)])
    return K[np.ix_(free,free)],G[:,free][:,:,free],areas/sum(areas)
def validate(path,metrics):
    with open(path,newline='') as f:
        rows=list(csv.reader(f))
    assert rows[0]==['schema','scalar-cavity-uncertainty-box','1']
    cases=defaultdict(dict);types={'C':22,'E':13,'S':8}
    # Schema strictness including complete and unique record identity, no nan.
    for r in rows[1:]:
        assert r[0] in types and len(r)==types[r[0]],r
        i=int(r[1]);key=(r[0],0 if r[0]=='C' else int(r[2]))
        assert key not in cases[i]
        v=np.array(r[2:],float);assert np.all(np.isfinite(v))
        cases[i][key]=v
    assert sorted(cases)==list(range(12))
    out=[];count=0;sparse_count=0
    for i,g in sorted(cases.items()):
        assert set(g)=={('C',0),('E',0),('E',1)}|{('S',j) for j in range(9)}
        c=g['C',0];n,kind,mode=map(int,c[:3]);f0=c[3];x=c[4:7];a=c[7:10];b=c[10:13];window=c[13:15];pad=c[15];status,attempts=map(int,c[16:18]);padded=c[18:20]
        assert n in (6,9,12) and kind==i%4 and attempts==2
        assert np.all(a<=b) and 0<a[0]<=b[0]<a[1]<=b[1]
        K,G,w=mesh(n)
        assert abs(w@x-f0)<1e-12
        def solve(p,sparse=False):
            nonlocal count,sparse_count
            lo,hi,f=p
            # Independent equivalent area mapping (no native coefficients).
            y=x+(1-x)*(f-f0)/(1-f0) if f>f0 else x*f/f0 if f<f0 else x
            assert abs(w@y-f)<2e-12 and np.all(y>=-1e-14) and np.all(y<=1+1e-14)
            eps=lo*(1-y)+hi*y
            M=np.tensordot(eps,G,axes=1)
            val=eigh(K,M,eigvals_only=True,subset_by_index=[mode,mode])[0]
            count+=1
            if sparse:
                sp=np.sort(eigsh(csr_matrix(K),M=csr_matrix(M),k=mode+1,sigma=0.,which="LM",v0=np.linspace(1.,2.,len(K)),tol=1e-12,return_eigenvectors=False))[mode]
                sparse_count+=1
                assert abs(sp/val-1)<1e-10
                return val,abs(sp/val-1)
            return val
        both=[solve(b,True),solve(a,True)];endpoints=np.array([v[0] for v in both]);sparse_error=max(v[1] for v in both)
        errors=[];samples=[]
        for j,p in enumerate((b,a)):
            r=g['E',j]
            assert np.allclose(r[1:4],p,rtol=0,atol=1e-14) and r[8]==1 and r[5]<pad
            assert abs(r[7]-p[2])<1e-12
            errors.append(abs(r[4]/endpoints[j]-1))
        for j in range(9):
            r=g['S',j];p=r[1:4]
            assert np.all(p>=a) and np.all(p<=b)
            lam=solve(p);samples.append(lam);errors.append(abs(r[4]/lam-1))
            assert r[5]<pad
        grid=np.array([solve(a+(b-a)*np.array(p)) for p in itertools.product(np.linspace(0,1,5),repeat=3)])
        assert abs(min(grid)/endpoints[0]-1)<1e-10 and abs(max(grid)/endpoints[1]-1)<1e-10
        assert min(grid)>=padded[0] and max(grid)<=padded[1]
        assert max(errors)<1e-8
        expected=0 if padded[0]>=window[0] and padded[1]<=window[1] else 1 if endpoints[1]*(1-pad)>window[1] or endpoints[0]*(1+pad)<window[0] else 2
        assert status==expected
        if kind==1:
            assert min(samples)>=window[0] and max(samples)<=window[1] and status==1
        out.append([i,n,kind,mode,status,attempts,endpoints[0],endpoints[1],min(samples),max(samples),max(errors),min(grid),max(grid),len(grid),max(samples)/min(samples),endpoints[1]/endpoints[0],sparse_error])
    with open(metrics,'w',newline='') as f:
        w=csv.writer(f);w.writerow(['case','n','kind','mode','status','corner_solves','exact_min','exact_max','sample_min','sample_max','relative_native_error','grid_min','grid_max','grid_count','sample_span_ratio','box_span_ratio','sparse_dense_relative_error']);w.writerows(out)
    print('cases',len(out),'reference eigensolves',count,'additional sparse endpoints',sparse_count,'max relative native error',max(row[10] for row in out),'inside',sum(r[4]==0 for r in out),'outside',sum(r[4]==1 for r in out))
if __name__=='__main__':validate(*sys.argv[1:])
