import csv,sys,math
from pathlib import Path
from collections import defaultdict
from fractions import Fraction
import mpmath as mp
mp.mp.dps=100
p=Path(sys.argv[1])
def table(name):
 return [{k:float(v) for k,v in r.items()} for r in csv.DictReader((p/(name+'.csv')).open())]
def groups(name,key):
 d=defaultdict(list)
 for r in table(name):d[key(r)].append(r)
 return d
edges=groups('edges',lambda r:int(r['id']));rhs=groups('rhs',lambda r:int(r['id']))
sol=groups('solutions',lambda r:(int(r['id']),int(r['method'])))
audit=groups('components',lambda r:int(r['id']))
def mm(f):return mp.mpf(f.numerator)/f.denominator
refs={};gapchecks=0;boundchecks=0;max_bound_ratio=0;max_gap_ratio=0;sum_nodes=0
for id,rs in rhs.items():
 n=len(rs);b=[Fraction(r['b']) for r in rs];es=[(int(e['i']),int(e['j']),Fraction(e['w'])) for e in edges[id]]
 adj=[[] for _ in range(n)]
 for i,j,w in es:adj[i].append((j,w));adj[j].append((i,w))
 for a in adj:a.sort()
 label=[-1]*n;members=[];ref=[mp.mpf(0)]*n
 for root in range(n):
  if label[root]>=0:continue
  label[root]=len(members);order=[root];parent={};weight={}
  for u in order:
   for v,w in adj[u]:
    if label[v]<0:label[v]=label[root];parent[v]=u;weight[v]=w;order.append(v)
  members.append(order);assert sum(b[i] for i in order)==0
  # Independent exact deterministic spanning tree resistance sum.
  k=len(order);sub={i:1 for i in order};rsum=Fraction(0)
  for v in reversed(order[1:]):
   s=sub[v];sub[parent[v]]+=s;rsum+=Fraction(s*(k-s),1)/weight[v]
  a=audit[id][label[root]]
  if k>1:
   assert a['gap_available'];gap=Fraction(k)/rsum
   assert Fraction(a['gap_lower'])<=gap;gapchecks+=1
   max_gap_ratio=max(max_gap_ratio,float(Fraction(a['gap_lower'])/gap))
  else:assert not a['gap_available']
  edgecount=sum(len(adj[i]) for i in order)//2
  if edgecount==k-1:
   # Exact rational tree solution using subtree loads.
   cum={i:b[i] for i in order};x={root:Fraction(0)}
   for v in reversed(order[1:]):cum[parent[v]]+=cum[v]
   for v in order[1:]:x[v]=x[parent[v]]+cum[v]/weight[v]
   mean=sum(x.values())/k
   for i in order:ref[i]=mm(x[i]-mean)
  else:
   # Independent high precision pinned solve of the exact represented graph.
   ix={v:i for i,v in enumerate(order)};L=mp.matrix(k,k)
   for v in order:
    for w,c in adj[v]:L[ix[v],ix[v]]+=mm(c);L[ix[v],ix[w]]-=mm(c)
   xp=mp.lu_solve(L[1:,1:],mp.matrix([mm(b[i]) for i in order[1:]]))
   x=[mp.mpf(0),*list(xp)];mean=sum(x)/k
   for i,v in enumerate(order):ref[v]=x[i]-mean
 assert label==[int(r['component']) for r in rs]
 refs[id]=(n,b,es,members,ref)
rows=[];max_res_delta=0;max_ref_error=0;passes=defaultdict(int);pinned_fail=0
for s in table('summary'):
 id,m=int(s['id']),int(s['method']);n,b,es,members,ref=refs[id];x=[Fraction(r['x']) for r in sol[id,m]]
 r=b.copy()
 for i,j,w in es:
  d=w*(x[i]-x[j]);r[i]-=d;r[j]+=d
 norm=math.hypot(*[float(v) for v in r]);err=float(mp.norm(mp.matrix([mm(v) for v in x])-mp.matrix(ref)))
 if m==1:
  sum_nodes+=n;reported=s['original_exact_residual'];delta=abs(norm-reported)/max(norm,5e-324)
  max_res_delta=max(max_res_delta,delta);assert delta<3e-15
  assert bool(s['converged'])==bool(s['solver_converged'] and norm<=s['target']*(1+2e-15))
  for j,order in enumerate(members):
   a=audit[id][j];mean=abs(sum(x[i] for i in order))/len(order);l1=sum(abs(r[i]) for i in order)
   assert Fraction(a['mean_upper'])>=mean and Fraction(a['residual_l1_upper'])>=l1
   e=mp.sqrt(sum((mm(x[i])-ref[i])**2 for i in order))
   assert a['error_available']
   # High precision reference approximation only for cyclic graph; allow
   # negligible 100-digit arithmetic residual in comparing an exact-zero case.
   assert e<=mp.mpf(a['error_upper'])+mp.mpf('1e-80'),(id,j,e,a)
   boundchecks+=1
   if a['error_upper']>0:max_bound_ratio=max(max_bound_ratio,float(e/mp.mpf(a['error_upper'])))
  if s['converged']:max_ref_error=max(max_ref_error,err)
 else:
  target=max(1e-12,1e-10*math.hypot(*map(float,b)))
  if s['converged'] and norm>target*(1+2e-15):pinned_fail+=1
 passes[m]+=int(s['converged'])
 rows.append([id,s['kind'],n,m,s['converged'],s['iterations'],norm,err])
with (p/'independent.csv').open('w') as f:
 w=csv.writer(f);w.writerow(['id','kind','n','method','native_converged','iterations','independent_exact_residual_norm','high_precision_reference_error_l2']);w.writerows(rows)
print('graph cases',len(refs),'native convergence counts',dict(passes),'exact component gap checks',gapchecks,'exact component mean/residual/error bounds',boundchecks,'max realized error/bound',max_bound_ratio,'max lower gap/reference formula',max_gap_ratio,'original fused residual components',sum_nodes,'max norm relative delta',max_res_delta,'max qualified absolute solution error',max_ref_error,'pinned successes not meeting original graph target',pinned_fail)
