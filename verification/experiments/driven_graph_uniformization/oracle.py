import csv,sys
import numpy as np
from scipy.linalg import expm
from collections import defaultdict
g=defaultdict(list)
for r in csv.DictReader(open(sys.argv[1])):g[int(r['case'])].append(r)
maxerr=0;maxsink=0;maxdefect=0;checks=0;ratio=0
for id,rs in g.items():
 n=len(rs);a=lambda k:np.array([float(r[k])for r in rs]);c=a('c');s=a('sink');x=a('x');p=a('power');y=a('result');K=np.diag(s)
 links=[(i-1,i,.25+(i%4)*.5)for i in range(1,n)]
 if id%4==0 and n>2:links.append((0,n-1,.125))
 if id%11==0:links=[]
 for i,j,w in links:K[i,i]+=w;K[j,j]+=w;K[i,j]-=w;K[j,i]-=w
 M=np.zeros((n+2,n+2));M[:n,:n]=-K/c[:,None];M[:n,n]=p/c;M[n+1,:n]=s
 t=float(rs[0]['time']);ref=expm(M*t)@np.r_[x,1.,0.]
 b=float(rs[0]['temp_bound']);sb=float(rs[0]['sink_bound']);se=float(rs[0]['sink_energy']);e=max(abs(y-ref[:n]));e_sink=abs(se-ref[n+1]);d=abs(float(rs[0]['defect']))
 maxerr=max(maxerr,e);maxsink=max(maxsink,e_sink);maxdefect=max(maxdefect,d);ratio=max(ratio,e/(b+1e-15));checks+=n
 tol=5e-13*max(1.,max(abs(ref)))
 assert e<=b+tol,(id,e,b)
 assert e_sink<=sb+tol,(id,e_sink,sb)
 assert d<=sum(c)*b+sb+tol,(id,d,b,sb)
 assert abs(float(rs[0]['injected'])-sum(p)*t)<=tol
print('cases',len(g),'independent nodes',checks,'sink integral checks',len(g),'max field error',maxerr,'max sink error',maxsink,'max balance defect',maxdefect,'max temp ratio',ratio)
# Selected high precision checks include tiny horizon, long horizon, isolated
# affine, signed sources, and nonzero sink. Inputs are exact binary64 values.
import mpmath as mp
mp.mp.dps=70
hp_err=0;hp_sink=0;hp_slack=0;hp_nodes=0
for id in (0,1,3,6,7,11,13,24,25,31,36,47):
 rs=g[id];n=len(rs);a=lambda k:[mp.mpf(float(r[k])) for r in rs]
 c,s,x,p=a('c'),a('sink'),a('x'),a('power')
 K=mp.diag(s)
 links=[(i-1,i,.25+(i%4)*.5)for i in range(1,n)]
 if id%4==0 and n>2:links.append((0,n-1,.125))
 if id%11==0:links=[]
 for i,j,w0 in links:
  w=mp.mpf(w0);K[i,i]+=w;K[j,j]+=w;K[i,j]-=w;K[j,i]-=w
 M=mp.matrix(n+2)
 for i in range(n):
  for j in range(n):M[i,j]=-K[i,j]/c[i]
  M[i,n]=p[i]/c[i];M[n+1,i]=s[i]
 target=mp.expm(M*mp.mpf(float(rs[0]['time'])))*mp.matrix(x+[1,0])
 b=mp.mpf(float(rs[0]['temp_bound']));sb=mp.mpf(float(rs[0]['sink_bound']))
 e=max(abs(mp.mpf(float(r['result']))-target[i])for i,r in enumerate(rs));se=abs(mp.mpf(float(rs[0]['sink_energy']))-target[n+1])
 # Explicit small float allowance: not a formal rounding envelope.
 allowance=mp.mpf('5e-15')*max(1,max(abs(v)for v in target))
 assert e<=b+allowance and se<=sb+allowance,(id,e,se,b,sb)
 hp_err=max(hp_err,float(e));hp_sink=max(hp_sink,float(se));hp_slack=max(hp_slack,float(max(e-b,se-sb,0)));hp_nodes+=n
print('70-digit selected cases',12,'nodes',hp_nodes,'temp max',hp_err,'sink max',hp_sink,'largest excess over truncation estimate',hp_slack)
