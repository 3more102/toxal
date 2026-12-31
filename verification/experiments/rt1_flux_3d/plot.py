import sys
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import pandas as pd
from pathlib import Path
r=pd.read_csv(sys.argv[1]);out=Path(sys.argv[2]);out.mkdir(exist_ok=True,parents=True)
fig,ax=plt.subplots(1,2,figsize=(11,4.7),layout='constrained')
# The three conductivity cases collapse after exact normalization; plot one
# representative curve and disclose the collapse rather than conceal overlap.
g=r[r.k==1.0]
ax[0].loglog(g.n,g.rt1_l2,'o-',label='RT1 (all k normalized)',color='#227b9d')
ax[0].loglog(g.n,g.rt0_l2,'s--',label='RT0 (all k normalized)',color='#bc7942')
ax[1].plot(g.n,g.rt0_over_rt1,'o-',label='All three k overlap',color='#1d8279')
ax[1].annotate(f"{g.rt0_over_rt1.iloc[-1]:.2f}×",(g.n.iloc[-1],g.rt0_over_rt1.iloc[-1]),xytext=(-42,-12),textcoords='offset points')
ax[0].set(xlabel='Subdivisions per axis',ylabel='Flux L2 error / conductivity',title='Second-order vs first-order flux convergence')
ax[1].set(xlabel='Subdivisions per axis',ylabel='RT0 error / RT1 error',title='Same declared face means, higher-order trace')
for a in ax:a.grid(alpha=.25);a.legend(fontsize=8)
fig.suptitle('Passive manufactured diffusion — local trace reconstruction',fontweight='bold')
fig.savefig(out/'rt1-convergence.png',dpi=150);fig.savefig(out/'rt1-convergence.pdf')
