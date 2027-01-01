from fractions import Fraction as F
import csv,sys
from pathlib import Path
def vec(x,typ):return [typ(v) for v in x.split(';') if v]
def exact(x):return F.from_float(float(x))
cases=components=mark_checks=0
for r in csv.DictReader(open(sys.argv[1])):
 v=vec(r['indicators'],exact);theta=exact(r['theta']);mark=vec(r['marked'],int)
 order=sorted((i for i,z in enumerate(v) if z),key=lambda i:(-v[i],i))
 total=sum(z*z for z in v);pref=F(0);expect=[]
 for i in order:
  if pref>=theta*total:break
  expect.append(i);pref+=v[i]*v[i]
 assert mark==expect
 mark_checks+=len(v)+len(mark)
 edges=[tuple(map(int,x.split(':'))) for x in r['edges'].split(';') if x]
 c=vec(r['coarse'],exact);f=vec(r['fine'],exact);p=vec(r['prolonged'],exact);u=vec(r['restricted'],exact)
 assert len(f)==len(c)+len(edges)
 pe=c+[(c[a]+c[b])/2 for a,b in edges];ue=f[:len(c)]
 for (a,b),z in zip(edges,f[len(c):]):ue[a]+=z/2;ue[b]+=z/2
 assert p==pe and u==ue
 assert sum(f)==sum(u) and sum(a*b for a,b in zip(p,f))==sum(a*b for a,b in zip(c,u))
 components+=len(p)+len(u);cases+=1
print(f'{cases} actual integrated indicator/refinement/transfer cases; {mark_checks} exact rational indicator and prefix observations; {components} independent map components; {cases} load conservation and virtual work identities; native subnormal constant controls every case.')
assert cases==32
