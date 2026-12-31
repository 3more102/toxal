import csv,sys
from pathlib import Path
import numpy as np
a,b = map(Path,sys.argv[1:3])
def load(p,n):return list(csv.DictReader(open(p/n)))
for n in ('source.csv','cells.csv','optical.csv'):
 assert (a/n).read_bytes()==(b/n).read_bytes(), n
n1=load(a,'nodes.csv');n2=load(b,'nodes.csv');assert len(n1)==len(n2)
tmax=0.
for x,y in zip(n1,n2):
 assert all(x[k]==y[k] for k in x if k!='T_K')
 tmax=max(tmax,abs(float(x['T_K'])-float(y['T_K'])))
qmax=0;wmax=0
for x,y in zip(load(a,'summary.csv'),load(b,'summary.csv')):
 assert all(x[k]==y[k] for k in x if k not in ('thermal_generated_W','wall_W','balance_W'))
 qmax=max(qmax,abs(float(x['thermal_generated_W'])-float(y['thermal_generated_W']))/float(x['source_W']))
 wmax=max(wmax,abs(float(x['wall_W'])-float(y['wall_W']))/float(x['source_W']))
assert tmax<2e-7 and qmax<1e-12 and wmax<1e-8
print('Exact source, cell density, optical ledger, nodal load; max temperature change K',tmax,'relative generated delta',qmax,'relative wall delta',wmax)
