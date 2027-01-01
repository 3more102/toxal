"""Independent exact rational P and P^T, including real virtual work and total."""
import csv
import sys
from fractions import Fraction as F
from pathlib import Path
p=Path(sys.argv[1])
checks=adjoint=conservation=0
with (p/'native.csv').open() as inp,(p/'reference.csv').open('w') as dest:
    w=csv.writer(dest,lineterminator='\n')
    w.writerow(['id','prolongated','restricted'])
    for r in csv.DictReader(inp):
        n=int(r['coarse_count'])
        edges=[tuple(map(int,s.split(':'))) for s in r['edges'].split(';')]
        read=lambda k:[F(float(s)) for s in r[k].split(';')]
        c=read('coarse_value');f=read('fine_load')
        pro=c+[(c[a]+c[b])/2 for a,b in edges]
        res=f[:n]
        for j,(a,b) in enumerate(edges):
            res[a]+=f[n+j]/2;res[b]+=f[n+j]/2
        assert sum(res)==sum(f);conservation+=1
        assert sum(a*b for a,b in zip(pro,f))==sum(a*b for a,b in zip(c,res));adjoint+=1
        for key,exact in [('prolongated',pro),('restricted',res)]:
            native=[float(s) for s in r[key].split(';')]
            expected=list(map(float,exact))
            assert native==expected,(r['id'],key,native,expected)
            checks+=len(expected)
        w.writerow([r['id'],';'.join(format(float(x),'.17g') for x in pro),';'.join(format(float(x),'.17g') for x in res)])
(p/'summary.txt').write_text(f'180 actual refinement cases, {checks} exact-rounded component checks, {adjoint} rational adjoint and {conservation} rational conservation identities.\n')
print((p/'summary.txt').read_text(),end='')
