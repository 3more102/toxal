import csv,sys
import numpy as np
from scipy.linalg import expm
from collections import defaultdict
g=defaultdict(list)
for r in csv.DictReader(open(sys.argv[1])):g[int(r['case'])].append(r)
maxerr=0; maxratio=0; ncheck=0
for id,rs in g.items():
 n=len(rs);c=np.array([float(r['c'])for r in rs]);s=np.array([float(r['sink'])for r in rs]);x=np.array([float(r['x'])for r in rs]);y=np.array([float(r['result'])for r in rs]);K=np.diag(s)
 links=[(i-1,i,.25+(i%4)*.5)for i in range(1,n)]
 if id%4==0 and n>2:links.append((0,n-1,.125))
 for a,b,v in links:K[a,a]+=v;K[b,b]+=v;K[a,b]-=v;K[b,a]-=v
 ref=expm(-float(rs[0]['time'])*K/c[:,None])@x
 err=max(abs(ref-y));bound=float(rs[0]['bound']);maxerr=max(maxerr,err);maxratio=max(maxratio,err/(bound+1e-15));ncheck+=n
 assert err<=bound+2e-13, (id,err,bound)
 assert min(y)>=min(0,min(x))-2e-13 and max(y)<=max(0,max(x))+2e-13
 if np.all(s==0):assert abs(c@x-c@y)<=sum(c)*bound+2e-12
print('cases',len(g),'independent states',ncheck,'max error',maxerr,'max error/bound (small float allowance)',maxratio)
