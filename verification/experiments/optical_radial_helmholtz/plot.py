import csv,sys
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
rows=list(csv.DictReader(open(sys.argv[1])));out=Path(sys.argv[2]);out.mkdir(exist_ok=True,parents=True)
q=[a for a in rows if int(a['stretch'])==0]
fig,ax=plt.subplots(1,2,figsize=(12,4.7))
for m in [0,2,5,8]:
 sub=[a for a in q if int(a['mode'])==m and int(a['boundary'])==0 and float(a['outer'])==36.]
 h=[(36-2)/int(a['N'])for a in sub];e=[float(a['native_vs_same_boundary_exact'])for a in sub]
 ax[0].loglog(h,e,'o-',label=f'm={m}')
ax[0].set_xlabel("Dimensionless mesh spacing");ax[0].set_ylabel("Native nodal RMS error vs Hankel");ax[0].grid(alpha=.3);ax[0].legend()
for bc,label in [(1,'Sommerfeld'),(2,'Curvature corrected'),(3,'Angular asymptotic')]:
 sub=[a for a in q if int(a['mode'])==8 and int(a['boundary'])==bc and abs((float(a['outer'])-2)/int(a['N'])-.05)<1e-12]
 ax[1].loglog([float(a['outer'])for a in sub],[float(a['rho_abs'])for a in sub],'o-',label=label)
ax[1].set_xlabel("Outer dimensionless radius");ax[1].set_ylabel("Analytic boundary reflection |rho|");ax[1].grid(alpha=.3);ax[1].legend()
fig.suptitle("Toxal | Homogeneous separable radial Helmholtz\nExact outgoing DtN reference; no full Maxwell or physical measurement");fig.tight_layout();fig.savefig(out/'radial_boundary_convergence.png',dpi=150);plt.close(fig)
