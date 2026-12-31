import csv,sys
from pathlib import Path
from scipy.special import hankel1
for path in sys.argv[1:]:
 rows=list(csv.DictReader(open(path)));n=int(rows[0]['N']);err=max(abs(complex(float(r['re']),float(r['im']))-hankel1(2,float(r['x']))/hankel1(2,2))for r in rows)
 assert err<1e-5
 print('N',n,'sampled max continuum error',err,'native scaled residual',rows[0]['residual'],'seconds',rows[0]['seconds'])
