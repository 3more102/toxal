import csv,sys
from collections import defaultdict
from pathlib import Path
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve
p=Path(sys.argv[1])
def rows(n):return list(csv.DictReader(open(p/n)))
def bucket(n):
 out=defaultdict(list)
 for r in rows(n):out[int(r["id"])].append(r)
 return out
ns=bucket("cross-nodes.csv"); cs=bucket("cross-cells.csv")
out=csv.writer(sys.stdout);out.writerow(["id","T_max_error_K","power_error_W","wall_error_W","max_free_error_W","max_cell_deltaT_K","max_stress_Pa","elastic_energy_error_J"])
stats=[]
for case in rows("cross.csv"):
 i=int(case["id"])
 a=ns[i];b=cs[i];xyz=np.array([[float(r[x]) for x in ("x","y","z")] for r in a])
 t=np.array([float(r["T"]) for r in a]);fixed=np.array([int(r["fixed"]) for r in a],bool)
 prescribed=np.array([float(r["dirichlet"]) for r in a]); f=np.array([float(r["load"]) for r in a]); rows_,cols_,vals=[],[],[]
 energy=0; stress_error=0; temp_error=0
 for c in b:
  ids=np.array([int(c[j]) for j in ("a","b","c","d")])
  P=xyz[ids]
  M=np.vstack([np.ones(4),P.T])
  vol=abs(np.linalg.det(M))/6.
  G=np.linalg.inv(M)[:,1:]
  K=1.7*vol*(G@G.T)
  rows_.extend(np.repeat(ids,4));cols_.extend(np.tile(ids,4));vals.extend(K.ravel())
  f[ids]+=(2.+(float(c["q_map"]) if int(case["mode"])==1 else 0.))*vol/4
  dT=t[ids].mean()-300
  temp_error=max(temp_error,abs(dT-float(c["deltaT"])))
  # full constraint: sigma = -E*alpha/(1-2nu) * dT on normal axes,
  # strain energy = (3/2) * E/(1-2nu) * alpha^2*dT^2*volume.
  s=np.array([float(c[x]) for x in ("sxx","syy","szz","sxy","syz","sxz")])
  expected=-2*dT
  stress_error=max(stress_error,np.max(abs(s-np.array([expected]*3+[0]*3))))
  energy+=.003*dT*dT*vol
 K=coo_matrix((vals,(rows_,cols_)),shape=(len(a),len(a))).tocsr()
 ref=prescribed.copy()
 if (~fixed).any(): ref[~fixed]=spsolve(K[~fixed][:,~fixed],f[~fixed]-K[~fixed][:,fixed]@ref[fixed])
 resid=f-K@ref
 result=[float(np.max(abs(t-ref))),abs(f.sum()-float(case["generated"])),abs(resid[fixed].sum()-float(case["wall"])),float(np.max(abs(resid[~fixed]))) if (~fixed).any() else 0.,temp_error,stress_error,abs(energy-float(case["elastic_energy"]))]
 assert np.max(abs(np.array([[float(r[x]) for x in ("ux","uy","uz")]for r in a])))==0
 assert result[0]<1.e-7 and result[1]<1.e-11 and result[2]<1.e-7 and result[3]<1.e-10 and result[4]<1.e-11 and result[5]<1.e-9 and result[6]<1.e-10,(i,result)
 out.writerow([i,*result]);stats.append(result)
print("independent max",np.array(stats).max(axis=0),file=sys.stderr)
