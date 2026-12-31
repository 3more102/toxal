import csv,sys
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
r=[list(map(float,x)) for x in csv.reader(open(sys.argv[1]))]
out=Path(sys.argv[2]);out.mkdir(exist_ok=True)
fig,ax=plt.subplots(1,2,figsize=(12,4.8),layout='constrained')
ratio=np.linspace(.72,1.28,300)
ax[0].plot(ratio,abs(1/(1-ratio**2*(1+.2j))),label='Continuum manufactured mode',color='black')
for n in [2,4,6]:
 q=[x for x in r if int(x[0])==n and x[3]==.2 and x[4]]
 ax[0].plot([x[2] for x in q],[x[11] for x in q],'o--',label=f'Native mesh {n}³')
ax[0].set(xlabel='Wavenumber / ideal modal wavenumber',ylabel='Projected scalar gain magnitude',title='Closed-cavity forced frequency response')
ax[0].legend();ax[0].grid(alpha=.3)
for k in [.8,1.,1.2]:
 q=[x for x in r if x[2]==k and x[3]==.2 and x[4]]
 ax[1].loglog([x[0] for x in q],[x[10] for x in q],'o-',label=f'k/k₀={k:g}')
q=[x for x in r if x[2]==1 and x[3]==.2 and x[4]]
ax[1].loglog([x[0] for x in q],[q[0][10]*q[0][0]/x[0] for x in q],'k--',label='Reference O(h)')
ax[1].set(xlabel='Box subdivisions per side',ylabel='Relative continuum field L2 error',title='First-order Nedelec spatial refinement')
ax[1].grid(True,which='both',alpha=.3);ax[1].legend()
fig.suptitle('Passive closed mathematical cavity • τ=0.2 • numerical verification only')
fig.savefig(out/'closed_response.png',dpi=180)
