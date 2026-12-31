import os
for k in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS"):os.environ[k]="1"
import csv,sys,collections,math
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve
from scipy.integrate import quad
from scipy.optimize import brentq
from numpy.polynomial.legendre import leggauss
groups=collections.defaultdict(lambda:collections.defaultdict(list))
for row in csv.reader(open(sys.argv[1])):groups[int(row[1])][row[0]].append(row)
MASK=(1<<64)-1
def lhs(n,seed):
    # Independent integer implementation of specified SplitMix sequence.
    def stream():
        state=seed
        while True:
            state=(state+0x9e3779b97f4a7c15)&MASK;z=state
            z=((z^(z>>30))*0xbf58476d1ce4e5b9)&MASK
            z=((z^(z>>27))*0x94d049bb133111eb)&MASK
            yield z^(z>>31)
    gen=stream();perm=list(range(n))
    for m in range(n,1,-1):
        cutoff=(1<<64)%m
        z=next(gen)
        while z<cutoff:z=next(gen)
        j=z%m;perm[j],perm[m-1]=perm[m-1],perm[j]
    return np.array([(i,perm[i],.75+.5*(i+(next(gen)>>11)*2**-53)/n,.5+(perm[i]+(next(gen)>>11)*2**-53)/n) for i in range(n)])
def mesh(n):
    xy=np.array([(i/n,j/n) for j in range(n+1) for i in range(n+1)])
    t=[]
    for j in range(n):
        for i in range(n):
            a=j*(n+1)+i;t.extend([(a,a+1,a+n+2),(a,a+n+2,a+n+1)])
    return xy,np.array(t)
def fem(n):
    xy,t=mesh(n);size=len(xy);I=[];J=[];D=[];r=np.zeros(size);areas=[]
    x,w=leggauss(4);x=(x+1)/2;w=w/2
    shape=[];weights=[]
    for a,wa in zip(x,w):
        for b,wb in zip(x,w):
            shape.append([1-a-(1-a)*b,a,(1-a)*b]);weights.append(wa*wb*(1-a))
    shape=np.array(shape);weights=np.array(weights)
    for ids in t:
        p=xy[ids];B=np.c_[np.ones(3),p]
        det=abs(np.linalg.det(B));grad=np.linalg.inv(B)[1:,:]
        local=det/2*grad.T@grad
        I.extend(np.repeat(ids,3));J.extend(np.tile(ids,3));D.extend(local.ravel())
        q=shape@p;f=2*(q[:,0]*(1-q[:,0])+q[:,1]*(1-q[:,1]))
        r[ids]+=det*shape.T@(weights*f);areas.append(det/2)
    mat=coo_matrix((D,(I,J)),shape=(size,size)).tocsr()
    free=np.where(np.all((xy>0)&(xy<1),axis=1))[0];u=np.zeros(size);u[free]=spsolve(mat[free][:,free],r[free])
    return np.dot(np.mean(u[t],axis=1),areas),max(u)
ref={n:fem(n) for n in (4,8,16,32)}
mean_ratio=math.log(1.25/.75)/.5
sd_ratio=math.sqrt((1.5**3-.5**3)/3*((1/.75-1/1.25)/.5)-mean_ratio**2)
def cdf(z):
    return quad(lambda k:min(1,max(0,z*k-.5)),.75,1.25,points=[i for i in (.5/z,1.5/z) if .75<i<1.25],epsabs=1e-13)[0]/.5
quant=[brentq(lambda z:cdf(z)-p,.4,2.) for p in (.05,.5,.95)]
rows=[];total=0;maxfem=0;maxsample=0;maxstats=0
for cid,g in sorted(groups.items()):
    a=g['R'][0];n,N,seed,constant=map(int,a[2:6]);p=np.array([list(map(float,r[2:])) for r in g['P']])
    expected=lhs(N,seed)
    if constant:expected[:,2:]=1
    sample_error=np.max(abs(p[:,1:5]-expected));maxsample=max(maxsample,sample_error);assert sample_error<1e-14
    ratios=p[:,4]/p[:,3];base=np.array([ref[n][0],ref[2*n][0],ref[n][1],ref[2*n][1]])
    pred=ratios[:,None]*base;native=p[:,5:9]
    err=np.max(abs(pred-native));maxfem=max(maxfem,err);assert err<5e-11
    cols=[*native.T,native[:,1]-native[:,0],native[:,3]-native[:,2]]
    for k,row in enumerate(g['S']):
        v=cols[k];threshold=.035 if k<4 else 0
        oracle=np.array([np.mean(v),np.std(v,ddof=1) if N>1 else 0,np.min(v),np.max(v),*np.quantile(v,[.05,.5,.95]),np.mean(v>threshold)])
        native_summary=np.array(list(map(float,row[3:])))
        error=np.max(abs(native_summary-oracle));maxstats=max(maxstats,error);assert error<1e-13
    rms=[np.sqrt(np.mean(cols[4]**2)),np.sqrt(np.mean(cols[5]**2))]
    assert np.max(abs(rms-np.array(list(map(float,a[6:])))))<1e-13
    exact=ratios[:,None]*np.array([1/36,1/16])
    errmesh=np.sqrt(np.mean((native[:,[1,3]]-exact)**2,axis=0))
    q=np.quantile(ratios,[.05,.5,.95])
    rows.append([cid,n,N,err,*errmesh,*rms,np.mean(ratios),np.std(ratios,ddof=1) if N>1 else 0,*q,np.mean(ratios>1.26),0 if constant else 1-cdf(1.26)])
    total+=N
with open(sys.argv[2],'w') as f:
    w=csv.writer(f);w.writerow(['case','coarse_n','samples','max_sparse_difference','fine_mean_rms_continuum_error','fine_max_rms_continuum_error','paired_mean_change_rms','paired_max_change_rms','ratio_mean','ratio_sample_sd','ratio_p05','ratio_p50','ratio_p95','ratio_exceed_1_26','exact_ratio_exceed_1_26']);w.writerows(rows)
print('paired samples',total,'native FE solves',2*total,'independent sparse reference meshes',len(ref),'max strata/point difference',maxsample,'max native/ref metric',maxfem,'max summary difference',maxstats)
print('analytic ratio mean, sd, quantiles, P(ratio>1.26):',mean_ratio,sd_ratio,quant,1-cdf(1.26))
for a in rows:print(a)
assert rows[2][4]<rows[0][4]/8 and rows[2][5]<rows[0][5]/8
