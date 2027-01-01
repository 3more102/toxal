"""Independent exact rational goal solve and transactional trace audit."""
import csv,sys,collections
from pathlib import Path
from fractions import Fraction as Q
p=Path(sys.argv[1])
def f(s):return Q.from_float(float(s))
def tab(n):return list(csv.DictReader((p/n).open()))
def group(n):
 d=collections.defaultdict(list)
 for r in tab(n):d[int(r['case'])].append(r)
 return d
def dot(a,b):return sum((x*y for x,y in zip(a,b)),Q(0))
def mv(a,x):return [dot(row,x) for row in a]
def solve(a,b):
 m=[row[:]+[v] for row,v in zip(a,b)];n=len(b)
 for i in range(n):
  assert m[i][i]>0
  for j in range(i+1,n):
   q=m[j][i]/m[i][i]
   if q:
    for k in range(i,n+1):m[j][k]-=q*m[i][k]
 x=[Q(0)]*n
 for i in reversed(range(n)):x[i]=(m[i][-1]-dot(m[i][i+1:n],x[i+1:]))/m[i][i]
 return x
mat,vec,steps,controls=map(group,['matrix.csv','vectors.csv','steps.csv','controls.csv'])
out=[];choices=collections.Counter();statuses=collections.Counter();wins=collections.Counter();rounds=0;checks=0
for row in tab('summary.csv'):
 k=int(row['case']);n=int(row['n']);a=[[Q(0)]*n for _ in range(n)]
 for m in mat[k]:a[int(m['i'])][int(m['j'])]=f(m['value'])
 b,c,w,x,z=[[f(r[key]) for r in vec[k]] for key in ('b','c','w','x_final','z_final')]
 exact=dot(c,solve(a,b));status=int(row['status']);statuses[status]+=1
 assert row['available']=='1' and status in (0,1,2,3,4)
 lo,hi=f(row['initial_lo']),f(row['initial_hi']);assert lo<=exact<=hi
 iterations=0;evals=1;prior=None
 for j,s in enumerate(steps[k]):
  assert int(s['round'])==j
  iterations+=int(s['primal_iterations'])+int(s['dual_iterations']);evals+=int(s['evals'])
  assert int(s['primal_iterations'])<=int(row['inner_cap']) and int(s['dual_iterations'])<=int(row['inner_cap'])
  assert int(s['evals'])<=3*(int(row['backtracks'])+1)
  sl,su=f(s['lower']),f(s['upper']);assert lo<=sl<=exact<=su<=hi
  wide=f(s['width']);before=f(s['previous_width']);assert wide>=su-sl and before>=hi-lo and wide<=before
  if prior is not None:assert before==prior
  choice=int(s['choice']);choices[choice]+=1
  if choice:
   assert wide<before and (sl>lo or su<hi)
   assert f(s['scale']) in [Q(1,2**i) for i in range(int(row['backtracks'])+1)]
   if choice in (1,3):assert s['primal_usable']=='1'
   if choice in (2,3):assert s['dual_usable']=='1'
  else:
   assert lo==sl and hi==su and wide==before
  lo,hi=sl,su;prior=wide;rounds+=1;checks+=1
 assert iterations==int(row['iterations'])<=int(row['budget']) and evals==int(row['cert_evals'])
 assert len(steps[k])<=int(row['round_cap']) and lo==f(row['lower'])<=exact<=f(row['upper'])==hi
 assert f(row['width'])>=hi-lo
 if status==0:assert hi-lo<=f(row['tolerance']) and f(row['width'])<=f(row['tolerance'])
 else:assert f(row['width'])>f(row['tolerance'])
 if status==2:assert iterations==int(row['budget'])
 if status==1:assert len(steps[k])==int(row['round_cap'])
 # Independently reconstruct represented corrected functional and exact
 # weighted bound; last certificate must cover both exact goal and its
 # actual correction identity (reported interval can be wider).
 r=[v-q for v,q in zip(b,mv(a,x))];s=[v-q for v,q in zip(c,mv(a,z))]
 dd=[a[i][i]-sum(abs(a[i][j])*w[j]/w[i] for j in range(n) if j!=i) for i in range(n)]
 assert all(v>0 for v in dd)
 center=dot(c,x)+dot(z,r)
 lastlo,lastup=f(row['last_lo']),f(row['last_hi'])
 assert lastlo<=exact<=lastup and lastlo<=center<=lastup
 vals={}
 for ctrl in controls[k]:
  assert ctrl['status']=='0'
  l,u=f(ctrl['lower']),f(ctrl['upper']);assert l<=exact<=u
  # comparison only for controls that didn't exceed realized adaptive work
  if int(ctrl['iterations'])<=iterations:
   wins[ctrl['mode']+(' better' if hi-lo<u-l else ' tied' if hi-lo==u-l else ' worse')]+=1
  vals[ctrl['mode']]=float(u-l)
 out.append([k,n,int(row['kind']),int(row['budget']),status,float(exact),float(f(row['initial_hi'])-f(row['initial_lo'])),float(hi-lo),vals['primal_only'],vals['balanced'],iterations,len(steps[k]),evals])
with (p/'independent.csv').open('w') as outstream:
 wr=csv.writer(outstream);wr.writerow(['case','n','kind','budget','status','exact_goal','initial_width','final_width','primal_only_width','balanced_width','iterations','rounds','evaluations']);wr.writerows(out)
print(len(out),'exact independent goal solves;',rounds,'transactional steps',dict(choices),'status',dict(statuses),'actual comparisons',dict(wins))
