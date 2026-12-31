from pathlib import Path
import csv,sys
import numpy as np
p=Path(sys.argv[1]);nodes={};cells={}
for row in csv.DictReader(open(p/"nodes.csv")):
 if row["nx"]=="32" and row["dt"]=="0.5" and float(row["time_s"]) in [10,20,40]:
  nodes.setdefault((row["law"],int(float(row["time_s"]))),[]).append(row)
for row in csv.DictReader(open(p/"cells.csv")):
 if row["nx"]=="32":cells.setdefault("32",[]).append(row)
for (law,time),nr in nodes.items():
 cr=cells["32"];lines=(p/f"{law}_t{time}.vtk").read_text().splitlines()
 i=next(j for j,s in enumerate(lines) if s.startswith("POINTS "));n=int(lines[i].split()[1]);assert n==len(nr)
 assert np.array_equal(np.array([list(map(float,l.split())) for l in lines[i+1:i+1+n]]),
                       np.array([[float(r[k]) for k in ['x_m','y_m','z_m']] for r in nr]))
 i+=1+n;assert lines[i]==f"CELLS {len(cr)} {len(cr)*5}"
 assert np.array_equal(np.array([list(map(int,l.split())) for l in lines[i+1:i+1+len(cr)]]),
                       np.array([[4,*[int(r[f'n{k}']) for k in range(4)]] for r in cr]))
 i+=1+len(cr);assert lines[i]==f"CELL_TYPES {len(cr)}";assert all(q=="10" for q in lines[i+1:i+1+len(cr)])
 i+=1+len(cr);assert lines[i]==f"POINT_DATA {n}";assert lines[i+1:i+3]==["SCALARS temperature_K double 1","LOOKUP_TABLE default"]
 assert np.array_equal(np.array([float(l) for l in lines[i+3:]]),np.array([float(r['theta_K'])+300 for r in nr]))
 print(law,time,"native VTK exact")
print(len(nodes),"native VTK files verified")
