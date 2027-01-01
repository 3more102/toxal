"""Exact Fraction squared-energy and threshold comparison, independent of limbs."""
import csv
import sys
from fractions import Fraction as F
from pathlib import Path
p=Path(sys.argv[1])
count=values=prefixes=0
with (p/'native.csv').open() as inp,(p/'reference.csv').open('w') as dest:
    writer=csv.writer(dest,lineterminator='\n')
    writer.writerow(['id','marked','prefix_count','positive_count'])
    for r in csv.DictReader(inp):
        theta=F(float(r['theta']))
        x=[F(float(s)) for s in r['values'].split(';')]
        order=sorted((i for i,v in enumerate(x) if v>0),key=lambda i:(-x[i],i))
        target=theta*sum((v*v for v in x),F(0))
        exact=[]
        acc=F(0)
        for i in order:
            assert acc<target
            exact.append(i);acc+=x[i]*x[i]
            prefixes+=1
            if acc>=target:break
        actual=[int(s) for s in r['marked'].split(';') if s]
        assert actual==exact,(r['id'],actual,exact)
        assert acc>=target
        count+=1;values+=len(x)
        writer.writerow([r['id'],';'.join(map(str,exact)),len(exact),len(order)])
(p/'summary.txt').write_text(f'{count} exact deterministic bulk selections; {values} finite indicators; {prefixes} exact minimal-prefix checks.\n')
print((p/'summary.txt').read_text(),end='')
