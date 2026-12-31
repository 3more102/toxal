import csv,sys
from pathlib import Path
p=Path(sys.argv[1]);r,=[r for r in csv.DictReader(open(p/'summary.csv')) if r['ppw']=='24' and float(r['C'])==.7 and float(r['index'])==1.5 and float(r['admittance_ratio'])==1.]
f=[z for z in csv.DictReader(open(p/'fields.csv')) if z['case']==r['case']];N=len(f);v=(p/'open_packet.vtk').read_text().splitlines()
i=v.index(f'POINTS {N} double')+1
for j in range(N):assert list(map(float,v[i+j].split()))==[j*float(r['dx']),0.,0.]
for title,key in [('E_initial','E0'),('E_final','Efinal'),('G_final_forward_half_edge','Hfinal')]:
 i=v.index('SCALARS '+title+' double 1')+2;assert list(map(float,v[i:i+N]))==[float(z[key]) for z in f]
i=v.index(f'LINES 1 {N+1}');assert list(map(int,v[i+1].split()))==[N]+list(range(N))
print('VTK',N,'points, one polyline;',6*N,'coordinate/scalar values exact (last G placeholder zero; physical edges N-1).')
