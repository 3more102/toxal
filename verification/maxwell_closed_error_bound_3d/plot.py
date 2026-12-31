import sys,csv
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
r=list(csv.DictReader(open(sys.argv[1]))); out=Path(sys.argv[2]);out.mkdir(exist_ok=True,parents=True)
fig,ax=plt.subplots(1,2,figsize=(12,4.6))
for family in range(4):
 data=[a for a in r if int(a['family'])==family];xs=[0,1,5,100]
 med=[np.median([float(a['native_upper'])/float(a['dual'])for a in data if int(a['steps'])==i])for i in xs]
 ax[0].plot(range(4),med,marker='o',label=f"{data[0]['dof']} free edges")
ax[0].set_xticks(range(4),[0,1,5,100]);ax[0].set_yscale('log');ax[0].set_xlabel("Mass CG budget");ax[0].set_ylabel("Residual dual upper / exact dual");ax[0].axhline(1,ls='--',c='black',lw=.8);ax[0].legend();ax[0].grid(alpha=.3)
data=[a for a in r if int(a['steps'])==100 and int(a['family'])==1];x=np.arange(9);m=[float(a['m_bound'])/float(a['m_error'])for a in data];km=[float(a['km_bound'])/float(a['km_error'])for a in data]
ax[1].plot(x,m,'o-',label='Weighted electric L2');ax[1].plot(x,km,'s-',label='Weighted curl + mass');ax[1].set_yscale('log');ax[1].set_xticks(x,[a['loss'] for a in data],rotation=20);ax[1].set_xlabel("Loss tangent (ratios .8, 1, 1.2 repeated)");ax[1].set_ylabel("State bound / actual discrete error");ax[1].axhline(1,ls='--',c='black',lw=.8);ax[1].grid(alpha=.3);ax[1].legend()
fig.suptitle("Toxal | Passive closed Maxwell numerical residual error bounds\nExact-arithmetic derivation; not continuum or rounding certification");fig.tight_layout();fig.savefig(out/'bound_effectivity.png',dpi=150);plt.close(fig)
