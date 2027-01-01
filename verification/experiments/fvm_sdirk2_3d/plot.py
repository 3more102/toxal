import sys
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import pandas as pd
from pathlib import Path
r=pd.read_csv(sys.argv[1]);out=Path(sys.argv[2]);out.mkdir(exist_ok=True,parents=True)
fig,ax=plt.subplots(1,2,figsize=(11.5,4.6),layout='constrained');colors=['#62738c','#b57b41','#207f93'];labels=['Backward Euler','Crank–Nicolson','SDIRK2']
for m in range(3):
 q=r[(r.variant==2)&(r.method==m)];ax[0].loglog(q.steps,q.exact_semidiscrete_error,'o-',label=labels[m],color=colors[m])
 q=r[(r.variant==0)&(r.method==m)];ax[1].loglog(q.dt*8,abs(q.first_value),'o-',label=labels[m],color=colors[m])
ax[0].set(xlabel='Steps to fixed time',ylabel='Maximum error vs exact semidiscrete (K)',title='Heterogeneous mixed-boundary diffusion')
ax[1].set(xlabel='Stiffness parameter λΔt',ylabel='Magnitude after one step',title='Stiff discrete mode damping')
for a in ax:a.grid(alpha=.25);a.legend()
fig.suptitle('Passive conduction: SDIRK2 temporal accuracy and damping',fontweight='bold')
fig.savefig(out/'sdirk2.png',dpi=150);fig.savefig(out/'sdirk2.pdf')
