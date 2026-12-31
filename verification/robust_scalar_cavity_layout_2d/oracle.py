import os
for k in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):os.environ[k]='1'
import collections,csv,sys,math
import numpy as np
from scipy.linalg import eigh
from scipy.special import logsumexp
groups=collections.defaultdict(lambda:collections.defaultdict(list))
for r in csv.reader(open(sys.argv[1])):groups[int(r[1])][r[0]].append(r[2:])
cache={};count=0;maxeig=maxgrad=maxcost=maxarea=0.;rows=[]
def mesh(n):
    if n in cache:return cache[n]
    ny=n*2//3;xy=np.array([(i/n,2*j/(3*ny)) for j in range(ny+1) for i in range(n+1)])
    ts=[]
    for j in range(ny):
        for i in range(n):
            a=j*(n+1)+i;ts.extend([(a,a+1,a+n+2),(a,a+n+2,a+n+1)])
    ts=np.array(ts);K=np.zeros((len(xy),len(xy)));G=np.zeros((3,len(xy),len(xy)));area=np.zeros(3)
    for ids in ts:
        B=np.c_[np.ones(3),xy[ids]];A=abs(np.linalg.det(B))/2
        grad=np.linalg.inv(B)[1:,:];g=min(2,int(np.mean(xy[ids,0])*3))
        K[np.ix_(ids,ids)]+=A*grad.T@grad
        G[g][np.ix_(ids,ids)]+=A*(np.ones((3,3))+np.eye(3))/12
        area[g]+=A
    free=np.where((xy[:,0]>0)&(xy[:,0]<1)&(xy[:,1]>0)&(xy[:,1]<2/3))[0]
    out=K[np.ix_(free,free)],G[:,free][:,:,free],area/sum(area);cache[n]=out;return out
def evaluate(n,x,scenarios,target,tau):
    global count
    K,G,w=mesh(n);result=[];grad=[]
    for lo,hi,f in scenarios:
        c,t=(1.,0.)
        if f>.4:c=(1-f)/.6;t=1-c
        elif f<.4:c=f/.4
        y=c*x+t;eps=lo+(hi-lo)*y
        M=np.tensordot(eps,G,axes=1)
        l,u=eigh(K,M,subset_by_index=[0,1]);count+=1
        lam=l[0];field=u[:,0];gap=(l[1]-lam)/lam
        err=lam/target-1;J=.5*err**2
        g=-lam*(hi-lo)*c*np.array([field@a@field for a in G])*err/target
        result.append([lam,J,gap,np.dot(w,y),c]);grad.append(g)
    r=np.array(result);j=r[:,1];worst=max(j);weights=np.exp((j-worst)/tau)
    return r,worst+tau*np.log(sum(weights)),worst,np.average(np.array(grad),axis=0,weights=weights)
for cid,g in sorted(groups.items()):
    cfg=g['R'][0];n,kind=map(int,cfg[:2]);target,tau=map(float,cfg[2:4]);accepted,evals,stop=map(int,cfg[4:7]);scenarios=np.array(g['S'],float)[:,1:]
    D=np.array(g['D'],float);V=np.array(g['V'],float);T=np.array(g['T'],float)
    assert len(T)*len(scenarios)==evals
    actual=[];graderr=costerr=eigerr=areaerr=0.
    for row in D:
        k=int(row[0]);x=row[1:4];nn=n if k<3 else 2*n
        r,J,W,grad=evaluate(nn,x,scenarios,target,tau)
        a=V[V[:,0]==k]
        eigerr=max(eigerr,np.max(abs(a[:,2]-r[:,0])/r[:,0]))
        costerr=max(costerr,np.max(abs(a[:,3]-r[:,1])),abs(J-row[4]),abs(W-row[5]))
        areaerr=max(areaerr,np.max(abs(a[:,6]-r[:,3])),abs(np.dot(mesh(nn)[2],x)-.4))
        graderr=max(graderr,np.max(abs(grad-row[6:9])))
        assert np.max(abs(a[:,4]-r[:,2]))<1e-7
        assert np.max(abs(a[:,7]-r[:,4]))<1e-14
        assert np.max(a[:,5])<1e-7
        actual.append([J,W])
    last=float('inf');assert sum(T[:,4])==accepted+1
    for row in T:
        x=row[9:12];r,J,W,grad=evaluate(n,x,scenarios,target,tau)
        # Row indices: trial,iteration,backtrack,step,accepted,gap_rejected,J,W,area,density[0..2],scenario objectives
        costerr=max(costerr,abs(J-row[6]),abs(W-row[7]),np.max(abs(r[:,1]-row[12:])))
        areaerr=max(areaerr,abs(np.dot(mesh(n)[2],x)-.4),abs(row[8]-.4))
        if row[4]:assert J<last or abs(J-last)<1e-14;last=J
    assert eigerr<1e-8 and graderr<1e-7 and costerr<1e-8 and areaerr<1e-12,(cid,eigerr,graderr,costerr,areaerr)
    # Independent finite difference of smooth scenario objective through
    # a physically area-preserving tangent at uniform initial design.
    x=np.full(3,.4);h=1e-5;d=np.array([1.,-1.,0.])
    a=evaluate(n,x+h*d,scenarios,target,tau)[1];b=evaluate(n,x-h*d,scenarios,target,tau)[1]
    adj=D[0,6]-D[0,7];fd=abs((a-b)/(2*h)-adj)
    assert fd<1e-7
    maxeig=max(maxeig,eigerr);maxgrad=max(maxgrad,graderr,fd);maxcost=max(maxcost,costerr);maxarea=max(maxarea,areaerr)
    rows.append([cid,n,kind,accepted,evals,stop,eigerr,graderr,fd,costerr,areaerr,actual[0][1],actual[1][1],actual[2][1],actual[3][1],actual[4][1]])
with open(sys.argv[2],'w') as f:
    w=csv.writer(f);w.writerow(['case','n','kind','accepted','scenario_evals','stop','relative_eigen_error','gradient_abs_error','fd_abs_error','objective_abs_error','area_abs_error','uniform_worst','nominal_worst','robust_worst','fine_nominal_worst','fine_robust_worst']);w.writerows(rows)
print('cases',len(rows),'independent generalized eigensolves',count,'max relative lambda',maxeig,'max gradient/FD',maxgrad,'max objective',maxcost,'area',maxarea)
for r in rows:print(r[:6],r[11:])
