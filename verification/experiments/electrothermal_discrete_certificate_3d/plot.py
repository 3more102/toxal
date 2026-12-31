import csv,sys
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
r=list(csv.DictReader(open(sys.argv[1])));o=Path(sys.argv[2]);o.mkdir(exist_ok=True,parents=True)
fig,ax=plt.subplots(1,2,figsize=(12,4.8))
for variant,lab,marker in [(0,'Low rank','x'),(1,'High rank','o')]:
 q=[a for a in r if int(a['variant'])==variant and int(a['point'])<12]
 ax[0].loglog([float(a['actual_temperature_l2'])for a in q],[float(a['temperature_upper'])for a in q],linestyle='',marker=marker,label=lab,alpha=.75)
lim=[1e-10,1e3];ax[0].plot(lim,lim,'--',c='gray',label='Unity (bound=actual)');ax[0].axhline(.05,ls=':',c='black',label='Certificate threshold');ax[0].set_xlim(1e-10,1);ax[0].set_ylim(1e-8,1e3);ax[0].set_xlabel('Independent full FEM temperature L2 error (K)');ax[0].set_ylabel('Coupled certified discrete upper bound (K)');ax[0].legend();ax[0].grid(alpha=.25)
q=[a for a in r if int(a['variant'])>=2];x=np.arange(len(q))
for key,lab,mark in [('thermal_only_bound','Thermal-only residual/alpha','x'),('actual_temperature_l2','Actual coupled state error','o'),('temperature_upper','Coupled upper bound','s')]:
 ax[1].semilogy(x,[float(a[key])for a in q],linestyle='',marker=mark,label=lab)
ax[1].axhline(.01,ls=':',color='black',label='.01 K tolerance');ax[1].set_xlabel('Wrong-voltage, thermal-solved trial cases');ax[1].set_ylabel('Temperature L2 (K)');ax[1].legend();ax[1].grid(alpha=.25)
fig.suptitle("Toxal | Coupled discrete state certificate\nConservative interval bounds for exact-real P1, not continuum/physical")
fig.tight_layout();fig.savefig(o/'coupled_certificate.png',dpi=150);plt.close(fig)
