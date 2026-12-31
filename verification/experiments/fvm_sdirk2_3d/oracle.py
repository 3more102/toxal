import sys, csv, numpy as np
from pathlib import Path
from scipy.linalg import solve, eigh
from collections import defaultdict
p=Path(sys.argv[1]);out=Path(sys.argv[2]);out.mkdir(parents=True,exist_ok=True)
def read(name):
 with open(p/(name+'.csv')) as f:return list(csv.DictReader(f))
s=read('summary');fields=defaultdict(list);ledger=defaultdict(list)
for r in read('fields'):fields[int(r['case'])].append(r)
for r in read('ledger'):ledger[int(r['case'])].append(r)
g=1-1/np.sqrt(2);b=1-g
def mean(seg,t,u):
 edges=[t]+[a for a,_ in seg if t<a<u]+[u]
 return sum((j-i)*next(v for t0,v in reversed(seg) if t0<=i) for i,j in zip(edges,edges[1:]))/(u-t)
def assembly(r,f,v):
 n=[int(r[j])for j in ['nx','ny','nz']];N=np.prod(n);edges=[np.linspace(0,1,k+1)for k in n] if v<2 else [np.array([0,.2,.7,1.2]),np.array([0,.3,.8]),np.array([0,.2,.5])]
 widths=[np.diff(e)for e in edges];coords=[(i%n[0],(i//n[0])%n[1],i//(n[0]*n[1]))for i in range(N)]
 k=np.array([float(x['k'])for x in f]);C=np.array([float(x['C'])for x in f]);Q=np.array([float(x['source'])for x in f]);T=np.array([float(x['initial'])-300 for x in f])
 vol=np.prod([[widths[a][q[a]]for a in range(3)]for q in coords],axis=1);M=C*vol;Q*=vol
 K=np.zeros((N,N));wallg=np.zeros(N);wallb=np.zeros(N);flux=np.zeros(N)
 for i,q in enumerate(coords):
  for a in range(3):
   otherarea=np.prod([widths[bb][q[bb]] for bb in range(3) if bb!=a])
   if q[a]+1<n[a]:
    other=list(q);other[a]+=1;j=other[0]+n[0]*(other[1]+n[1]*other[2])
    G=otherarea/(widths[a][q[a]]/(2*k[i])+widths[a][other[a]]/(2*k[j]))
    K[i,i]+=G;K[j,j]+=G;K[i,j]-=G;K[j,i]-=G
   if v>=2 and a==0:
    if q[a]==0:
     G=otherarea/(widths[a][0]/(2*k[i]));wallg[i]+=G;wallb[i]+=G
    if q[a]==n[a]-1:
     G=otherarea/(widths[a][-1]/(2*k[i])+1/2);wallg[i]+=G;wallb[i]-=G
   if v>=2 and a==1 and q[a]==0:flux[i]=-.4*otherarea
 K+=np.diag(wallg)
 return M,K,Q,T,wallg,wallb,flux
rows=[];limits=defaultdict(float)
for r in s:
 case=int(r['case']);v=int(r['variant']);m=int(r['method']);dt=float(r['dt']);steps=int(r['steps']);f=fields[case];rowsn=ledger[case];M,K,Q,T,wg,wb,flux=assembly(r,f,v);initial=T.copy();N=len(T);D=np.diag(M)/dt
 sqrtM=np.sqrt(M);a=K/sqrtM[:,None]/sqrtM[None,:];ev,U=eigh(a);ev=np.maximum(ev,0)
 z=T.copy();maxrow=0
 for i in range(steps):
  t=i*dt;u=(i+1)*dt
  scale=mean([(0,1),(.13,3),(.27,.5)],t,u) if v==3 else 1
  fs=mean([(0,1),(.09,2),(.31,.25)],t,u) if v==3 else 1
  q=Q*scale;wall=flux*fs;B=q+wb-wall
  old=T.copy()
  if m<2:
   th=1 if m==0 else .5
   T=old+solve(D+th*K,B-K@old,assume_a='pos')
   rateT=(1-th)*old+th*T
  else:
   R1=solve(D+g*K,B-K@old,assume_a='pos');Y1=old+g*R1;base=old+b*R1
   R2=solve(D+g*K,B-K@base,assume_a='pos');T=base+g*R2;rateT=b*Y1+g*T
  loc=M*(T-old);sg=dt*np.sum(q);ow=dt*np.sum(wg*rateT-wb+wall);st=np.sum(loc);bl=sg-ow-st;lc=np.max(np.abs(dt*(B-K@rateT)-loc))
  row=rowsn[i]
  for nm,expected in [('source',sg),('outward',ow),('stored',st),('balance',bl),('max_cell',lc)]:
   err=abs(float(row[nm])-expected);limits[nm]=max(limits[nm],err);maxrow=max(maxrow,err);assert err<3e-9*max(1,abs(expected)),(case,i,nm,err,expected,row[nm])
  # Exact semidiscrete time integration of the same interval-averaged load.
  phi=np.ones(len(ev))*dt;mask=ev>1e-12;phi[mask]=-np.expm1(-dt*ev[mask])/ev[mask]
  z=(U@(np.exp(-dt*ev)*(U.T@(sqrtM*z))+phi*(U.T@(B/sqrtM))))/sqrtM
 native=np.array([float(x['final'])-300 for x in f]);err=np.max(np.abs(native-T));limits['field']=max(limits['field'],err);assert err<2e-9*max(1,np.max(np.abs(T))),(case,err)
 ex=np.max(np.abs(native-z));assert len(rowsn)==steps and int(r['accepted'])==steps
 if v==0:
  Z=float(r['param']);R=1/(1-Z) if m==0 else (1+Z/2)/(1-Z/2) if m==1 else (1+(1-2*g)*Z)/(1-g*Z)**2
  assert abs(native[0]-R)<2e-11
 rows.append([case,v,m,steps,dt,N,err,ex,maxrow,native[0],np.max(np.abs(native)),float(r['max_global']),float(r['max_cell'])])
with open(out/'reference.csv','w')as f:
 w=csv.writer(f);w.writerow(['case','variant','method','steps','dt','cells','direct_field_max','exact_semidiscrete_error','max_ledger_diff','first_value','max_abs_field','native_global_balance','native_cell_balance']);w.writerows(rows)
print('native cases',len(rows),'cell values',sum(x[5]for x in rows),'ledger rows',sum(x[3]for x in rows),'max independent differences',dict(limits))
for v in [1,2]:
 for m in [0,1,2]:
  q=[x for x in rows if x[1]==v and x[2]==m];errors=np.array([x[7]for x in q]);order=np.log2(errors[:-1]/errors[1:]);print('variant',v,'method',m,'errors',errors,'order',order)
  assert order[-1]>(.9 if m==0 else 1.9)
q=[x for x in rows if x[1]==0 and x[4]==125.];print('z=-1000',[(x[2],x[9])for x in q])
