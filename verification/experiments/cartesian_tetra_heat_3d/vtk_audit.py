import csv,sys
from pathlib import Path
p=Path(sys.argv[1]);r,=[r for r in csv.DictReader(open(p/'summary.csv')) if r['N']=='8' and r['kind']=='0' and r['skew']=='1']
n=[q for q in csv.DictReader(open(p/'nodes.csv')) if q['case']==r['case']];c=[q for q in csv.DictReader(open(p/'cells.csv')) if q['case']==r['case']]
v=(p/'cartesian_tetra_coupon.vtk').read_text().splitlines();N=len(n);M=len(c)
i=v.index(f'POINTS {N} double')+1
for j,q in enumerate(n):assert list(map(float,v[i+j].split()))==[float(q[k]) for k in 'xyz']
i=v.index(f'CELLS {M} {5*M}')+1
for j,q in enumerate(c):assert list(map(int,v[i+j].split()))==[4]+[int(q[k]) for k in ('n0','n1','n2','n3')]
for name,k in [('nodal_load_W','load_W'),('temperature_K','T_K')]:
 i=v.index(f'SCALARS {name} double 1')+2;assert list(map(float,v[i:i+N]))==[float(q[k]) for q in n]
i=v.index('SCALARS average_heat_W_m3 double 1')+2;assert list(map(float,v[i:i+M]))==[float(q['q_W_m3']) for q in c]
print('VTK',N,'nodes',M,'tetrahedra,',5*N+6*M,'exact coordinate/connectivity/scalar values')
