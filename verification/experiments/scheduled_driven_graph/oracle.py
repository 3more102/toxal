import csv,sys
import numpy as np
from scipy.linalg import expm
from collections import defaultdict
g=defaultdict(list)
for r in csv.DictReader(open(sys.argv[1])):g[int(r['case'])].append(r)
ledger={(int(r["case"]),int(r["segment"])):r for r in csv.DictReader(open(sys.argv[2]))}
maxerr=maxsink=maxdef=maxledger=0;checks=steps=0
for id,rs in g.items():
 n=len(rs);x=np.array([float(r['initial'])for r in rs]);y=np.array([float(r['result'])for r in rs]);previous=None;z=0.;totalp=0
 for k in range(2+id%5):
  c=np.array([.5+((i+id+k*3)%9)*.25 for i in range(n)]);s=np.array([1. if (id+k)%2 and i%3==0 else 0. for i in range(n)]);p=np.array([((i*5+id+k*3)%11-5)/8. for i in range(n)]);K=np.diag(s)
  e_before=(previous if previous is not None else c)@x
  if previous is not None:x=x*previous/c
  e_after=c@x
  links=[(i-1,i,.25+((i+k)%4)*.5)for i in range(1,n)if (id+k)%7!=0]
  if (id+k)%4==0 and n>2 and (id+k)%7!=0:links.append((0,n-1,.125))
  for a,b,w in links:K[a,a]+=w;K[b,b]+=w;K[a,b]-=w;K[b,a]-=w
  t=0 if (id+k)%8==0 else (50. if (id+k)%7==0 else .25*((id+k)%6+1))
  M=np.zeros((n+2,n+2));M[:n,:n]=-K/c[:,None];M[:n,n]=p/c;M[n+1,:n]=s
  v=expm(M*t)@np.r_[x,1.,0.]
  x=v[:n];z+=v[n+1];totalp+=sum(p)*t;previous=c;steps+=1
  a=ledger[id,k];bt=float(a["temp_bound"]);bs=float(a["sink_bound"]);slack=5e-13*max(1.,abs(z),abs(c@x));
  # Exact-reference segment endpoint energy and integrated cumulative sink.
  ed=abs(float(a["final"])-c@x);maxledger=max(maxledger,ed)
  assert ed<=sum(c)*bt+slack,(id,k,ed,bt)
  assert abs(float(a["injected"])-sum(p)*t)<=slack
  assert abs(float(a["before"])-float(a["after"])+float(a["jump"]))<=slack
  sn=sum(float(ledger[id,j]["sink"])for j in range(k+1));assert abs(sn-z)<=bs+slack
 e=max(abs(y-x));es=abs(float(rs[0]['sink'])-z);de=abs(float(rs[0]['defect']))
 b=float(rs[0]['temp_bound']); sb=float(rs[0]['sink_bound']);tol=5e-13*max(1.,max(abs(x)),abs(z))
 assert e<=b+tol,(id,e,b);assert es<=sb+tol,(id,es,sb);assert abs(float(rs[0]['injected'])-totalp)<=tol
 assert de<=sum(previous)*b+sb+tol,(id,de,b,sb)
 maxerr=max(maxerr,e);maxsink=max(maxsink,es);maxdef=max(maxdef,de);checks+=n
print('cases',len(g),'segments',steps,'reference states',checks,'sink checks',len(g),'temp max',maxerr,'sink max',maxsink,'balance max',maxdef,'segment energy max error',maxledger)
# High precision selected trajectories, explicit capacity jump and augmented
# sink integral. Truncation estimate excludes roundoff, allow small float slack.
import mpmath as mp
mp.mp.dps=70
hpe=hps=0;hc=hs=0
for id in (0,1,7,14,21,41):
 rs=g[id];n=len(rs);x=mp.matrix([mp.mpf(float(r['initial']))for r in rs]);old=None;z=mp.mpf(0)
 for k in range(2+id%5):
  c=[mp.mpf(.5+((i+id+k*3)%9)*.25)for i in range(n)];s=[mp.mpf(1 if (id+k)%2 and i%3==0 else 0)for i in range(n)];p=[mp.mpf(((i*5+id+k*3)%11-5)/8.)for i in range(n)];K=mp.diag(s)
  if old is not None:x=mp.matrix([x[i]*old[i]/c[i]for i in range(n)])
  links=[(i-1,i,.25+((i+k)%4)*.5)for i in range(1,n)if (id+k)%7!=0]
  if (id+k)%4==0 and n>2 and (id+k)%7!=0:links.append((0,n-1,.125))
  for a,b,w0 in links:
   w=mp.mpf(w0);K[a,a]+=w;K[b,b]+=w;K[a,b]-=w;K[b,a]-=w
  t=mp.mpf(0 if (id+k)%8==0 else (50. if (id+k)%7==0 else .25*((id+k)%6+1)))
  M=mp.matrix(n+2)
  for i in range(n):
   for j in range(n):M[i,j]=-K[i,j]/c[i]
   M[i,n]=p[i]/c[i];M[n+1,i]=s[i]
  q=mp.expm(M*t)*mp.matrix(list(x)+[1,0]);x=mp.matrix(list(q)[:n]);z+=q[n+1];old=c;hs+=1
 er=max(abs(mp.mpf(float(r['result']))-x[i])for i,r in enumerate(rs));es=abs(mp.mpf(float(rs[0]['sink']))-z)
 slack=mp.mpf('5e-15')*max(1,max(abs(q)for q in x),abs(z))
 assert er<=mp.mpf(float(rs[0]['temp_bound']))+slack and es<=mp.mpf(float(rs[0]['sink_bound']))+slack
 hpe=max(hpe,float(er));hps=max(hps,float(es));hc+=n
print('70-digit cases',6,'segments',hs,'nodes',hc,'temp max',hpe,'sink max',hps)
