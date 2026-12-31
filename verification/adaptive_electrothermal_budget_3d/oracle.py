import os
for k in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):os.environ[k]='1'
import csv,sys,collections,itertools
import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import spsolve
from numpy.polynomial import Polynomial
from numpy.polynomial.legendre import leggauss
data=collections.defaultdict(lambda:collections.defaultdict(list))
for r in csv.reader(open(sys.argv[1])):data[int(r[1])][r[0]].append(r[2:])
def exact(kind):
    edges=np.array([0,.5 if kind else .375,.5625 if kind else .5,1]);lengths=np.diff(edges);sig=np.array([1.,.07,1.]);k=np.array([1.,.12,1.]);fe=np.array([0.,4.,0.]);heat=np.array([1.,120.,1.])
    cumulative=np.r_[0,np.cumsum(fe*lengths)[:-1]]
    fields=[Polynomial([a,b]) for a,b in zip(cumulative,fe)]
    e0=(-1-sum(f.integ()(h)/s for f,h,s in zip(fields,lengths,sig)))/sum(lengths/sig)
    fields=[f+e0 for f in fields]
    Vs=[];v0=0;qs=[]
    for f,h,s,q in zip(fields,lengths,sig,heat):
        v=Polynomial([v0])-f.integ()/s;Vs.append(v);v0=v(h);qs.append(Polynomial([q])+f*f/s)
    thermal=[];base=0
    for q,h in zip(qs,lengths):
        f=q.integ()+base;thermal.append(f);base=f(h)
    tf0=-sum(f.integ()(h)/s for f,h,s in zip(thermal,lengths,k))/sum(lengths/k)
    Ts=[];t0=300
    for f,h,s in zip(thermal,lengths,k):
        T=Polynomial([t0])-(f+tf0).integ()/s;Ts.append(T);t0=T(h)
    def eval(x,polys):
        idx=np.clip(np.searchsorted(edges,x,side='right')-1,0,2)
        out=np.zeros_like(x,dtype=float)
        for i in range(3):out[idx==i]=polys[i](x[idx==i]-edges[i])
        return out
    return edges,lambda x:eval(x,Vs),lambda x:eval(x,Ts)
def quad(n):
    x,w=leggauss(n);x=(x+1)/2;w=w/2;Q=[];W=[]
    for i,a in enumerate(x):
        for j,b in enumerate(x):
            for k,c in enumerate(x):Q.append([(1-a)*(1-b)*(1-c),a,(1-a)*b,(1-a)*(1-b)*c]);W.append(w[i]*w[j]*w[k]*(1-a)**2*(1-b))
    return np.array(Q),np.array(W)
Q,W=quad(5)
# independent explicit symbolic edge bisection for every mask
edges=list(itertools.combinations(range(4),2));counts=[]
for mask in range(64):
    kids=[{0,1,2,3}]
    for j,(a,b) in enumerate(edges):
        if not mask&(1<<j):continue
        new=[]
        for child in kids:
            if a in child and b in child:new.extend([(child-{a})|{4+j},(child-{b})|{4+j}])
            else:new.append(child)
        kids=new
    counts.append(len(kids))
counts=np.array(counts)
def closure(old_t,nn):
    sort=np.sort(old_t,axis=1);e=np.stack([sort[:,[a,b]] for a,b in edges],axis=1)
    unique,inv=np.unique(e.reshape(-1,2),axis=0,return_inverse=True);eid=inv.reshape(-1,6)
    def measure(mark):
        used=np.zeros(len(unique),dtype=bool)
        if mark:used[eid[list(mark)].ravel()]=True
        mask=np.sum(used[eid]*(1<<np.arange(6)),axis=1)
        return nn+np.count_nonzero(used),int(np.sum(counts[mask])),counts[mask]
    return measure
def mark(eta,threshold,total):
    if total<=threshold:return []
    z=np.asarray(eta,dtype=np.longdouble);scale=max(z);target=np.longdouble(.5)*np.sum((z/scale)**2,dtype=np.longdouble)
    order=sorted(range(len(z)),key=lambda i:(-z[i],i));out=[];sum_=np.longdouble(0)
    for i in order:
        if z[i]==0:break
        out.append(i);sum_+=(z[i]/scale)**2
        if sum_>=target:break
    return out
rows=[];states=[];maxV=maxT=maxJ=maxbalance=0.;oracle_closure=0;probes=0
for cid,g in sorted(data.items()):
    r=g['R'][0];kind,uniform,cap,partial,maxr,nn,ne,stop,qualified=map(int,r[:9]);target_e,target_t,power,heat=map(float,r[9:])
    N=np.array(g['N'],float);xy=N[:,1:4];v=N[:,4];temp=N[:,5]
    Tc=np.array(g['T'],float);t=Tc[:,1:5].astype(int);sig,k,fe,q,J,heated=Tc[:,5:].T
    assert len(xy)==nn and len(t)==ne and ne<=cap
    bounds,V,T=exact(kind);coords=xy[t];center=np.mean(coords[:,:,0],axis=1);roi=(center>=bounds[1])&(center<bounds[2])
    assert np.array_equal(sig,np.where(roi,.07,1.)) and np.array_equal(k,np.where(roi,.12,1.))
    assert np.array_equal(fe,np.where(roi,4.,0.)) and np.array_equal(q,np.where(roi,120.,1.))
    assert np.max(abs(heated-q-J))<1e-9
    face=collections.Counter(tuple(sorted(tt[j] for j in range(4) if j!=omit)) for tt in t for omit in range(4));assert max(face.values())<=2
    boundary=np.array(sorted(set(j for f,c in face.items() if c==1 for j in f)));free=np.setdiff1d(np.arange(nn),boundary)
    D=np.concatenate([np.ones((ne,4,1)),coords-coords[:,0:1,:]],axis=2);det=np.abs(np.linalg.det(D));vol=det/6
    grad=np.linalg.inv(D)[:,1:,:].transpose(0,2,1)
    local=vol[:,None,None]*np.einsum('eid,ejd->eij',grad,grad)
    ii=np.broadcast_to(t[:,:,None],(ne,4,4)).ravel();jj=np.broadcast_to(t[:,None,:],(ne,4,4)).ravel()
    def assemble(c):return sp.coo_matrix(((c[:,None,None]*local).ravel(),(ii,jj)),shape=(nn,nn)).tocsr()
    Ke,Kt=assemble(sig),assemble(k)
    def load(f):
        result=np.zeros(nn);np.add.at(result,t.ravel(),np.repeat(vol*f/4,4));return result
    def solve(K,b,bc):
        z=np.zeros(nn);z[boundary]=bc(xy[boundary,0]);z[free]=spsolve(K[free][:,free],b[free]-K[free][:,boundary]@z[boundary]);return z
    be=load(fe);rv=solve(Ke,be,V);gradV=np.einsum('ea,ead->ed',rv[t],grad);refJ=sig*np.einsum('ed,ed->e',gradV,gradV)
    bt=load(q+refJ);rt=solve(Kt,bt,T)
    ev=float(np.max(abs(rv-v)));et=float(np.max(abs(rt-temp)));ej=float(np.max(abs(refJ-J)))
    bal=max(abs(sum(be)+sum((Ke@v-be)[boundary])),abs(sum(bt)+sum((Kt@temp-bt)[boundary])))
    assert ev<1e-8 and et<1e-7 and ej<1e-6 and bal<1e-7,(cid,ev,et,ej,bal)
    assert abs(np.dot(refJ,vol)-power)<1e-7 and abs(sum(bt)-heat)<1e-7
    maxV=max(maxV,ev);maxT=max(maxT,et);maxJ=max(maxJ,ej);maxbalance=max(maxbalance,bal)
    x=np.einsum('qa,ead->eqd',Q,coords)[:,:,0];u=np.einsum('qa,ea->eq',Q,v[t]);h=np.einsum('qa,ea->eq',Q,temp[t])
    vE=det[:,None]*W[None,:]*(u-V(x))**2;tE=det[:,None]*W[None,:]*(h-T(x))**2
    l2v=np.sqrt(np.sum(vE));l2t=np.sqrt(np.sum(tE));roiv=np.sqrt(np.sum(vE[roi])/sum(vol[roi]));roit=np.sqrt(np.sum(tE[roi])/sum(vol[roi]))
    cycles=np.array(g['C'],float);assert qualified==(cycles[-1,3]<=target_e and cycles[-1,4]<=target_t)
    for c in cycles:
        if c[13]:assert c[10]<=cap and max(c[19:23])<1e-12
        if c[14] and c[13]:assert c[12]>cap and c[7]<c[8] and c[15]>0
    indicators=np.array(g['H'],float)[:,1:]
    if g['A']:
        cn,ct=map(int,g['A'][0]); candidates=[z for z in states if z[0]==kind and z[1]==uniform and len(z[2])==cn and len(z[3])==ct and np.array_equal(xy[:cn],z[2])]
        if candidates:
            z=candidates[-1];old_t=z[3];old_eta=z[4];old_vol=z[5];old_tot=z[6];measure=closure(old_t,cn)
            req=sorted(set(mark(old_eta[:,0],target_e,old_tot[0]))|set(mark(old_eta[:,1],target_t,old_tot[1])))
            c=cycles[np.where(cycles[:,13]>0)[0][-1]]
            assert len(req)==c[8] and measure(req)[:2]==tuple(c[11:13])
            chosen=[]
            if c[14]:
                def score(i):
                    a=np.longdouble(old_eta[i,0])/np.longdouble(old_tot[0]) if old_tot[0]>target_e else 0
                    b=np.longdouble(old_eta[i,1])/np.longdouble(old_tot[1]) if old_tot[1]>target_t else 0
                    return a*a+b*b
                for i in sorted(req,key=lambda i:(-score(i),i))[:128]:
                    probes+=1
                    if measure(chosen+[i])[1]<=cap:chosen.append(i)
            else:chosen=req
            actual=sorted(int(a[0]) for a in g['M'])
            assert sorted(chosen)==actual,(cid,len(chosen),len(actual))
            nexp,cexp,kids=measure(chosen);par=np.array(g['P'],int)[:,1]
            assert nexp==nn and cexp==ne and np.array_equal(kids,np.bincount(par,minlength=ct))
            assert np.max(abs(np.bincount(par,weights=vol,minlength=ct)-old_vol)/old_vol)<1e-12
            oracle_closure+=1
    states.append((kind,uniform,xy,t,indicators,vol,cycles[-1,3:5]))
    rows.append([cid,kind,uniform,cap,partial,maxr,nn,ne,stop,qualified,l2v,l2t,roiv,roit,int(sum(roi)),sum(vol[roi]),float(np.sum(vol*J)),ev,et,ej,bal])
with open(sys.argv[2],'w') as f:
    w=csv.writer(f);w.writerow(['id','kind','uniform','cap','partial','max_refines','nodes','cells','stop','qualified','vol_L2_V','vol_L2_T','layer_RMS_V','layer_RMS_T','layer_cells','layer_volume','joule_power','native_V_err','native_T_err','native_J_err','balance']);w.writerows(rows)
print('cases',len(rows),'independent sparse solves',2*len(rows),'max V,T,J,balance',maxV,maxT,maxJ,maxbalance,'independently replayed closure schemes',oracle_closure,'greedy probes',probes)
for r in rows:print(r[:10],r[10:16])
