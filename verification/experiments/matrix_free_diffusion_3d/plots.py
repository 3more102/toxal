import csv,pathlib,sys
import matplotlib.pyplot as plt
p=pathlib.Path(sys.argv[1]);out=pathlib.Path(sys.argv[2]);out.mkdir(exist_ok=True)
c=list(csv.DictReader(open(p/'cost.csv')));r=list(csv.DictReader(open(p/'oracle.csv')))
fig,ax=plt.subplots(1,2,figsize=(10,4),layout='constrained')
for m,label in [('csr','Assembled CSR'),('mf','Matrix-free factors')]:
 for mode,mark in [(0,'o'),(1,'s'),(2,'^')]:
  z=[a for a in c if a['id'].endswith('_'+str(mode))and a['method']==m]
  ns=[int(a['id'].split('_')[0]) for a in z]
  ax[0].loglog(ns,[int(a['peak'])/1e6 for a in z],marker=mark,label=f'{label}, case {mode}')
  ax[1].loglog(ns,[float(a['us'])/1000 for a in z],marker=mark,label=f'{label}, case {mode}')
ax[0].set(xlabel='Axial divisions',ylabel='Tracked peak allocation (MB)',title='Setup + solve memory')
ax[1].set(xlabel='Axial divisions',ylabel='O2 measured time (ms)',title='Shared-system timing, not guaranteed')
for a in ax:a.grid(alpha=.3,which='both');a.legend(fontsize=7)
fig.suptitle('Stationary scalar diffusion on synthetic tetrahedral coupons')
fig.savefig(out/'memory_time.png',dpi=170);plt.close(fig)
fig,ax=plt.subplots(figsize=(6,4),layout='constrained')
z=[a for a in r if a['mode']=='0']
ax.loglog([int(a['n']) for a in z],[float(a['continuum_centroid_rms']) for a in z],'-o')
ax.set(xlabel='Axial mesh divisions',ylabel='Volume-weighted centroid RMS (K)',title='P1 interpolation vs exact quadratic continuum')
ax.grid(alpha=.3,which='both');fig.savefig(out/'convergence.png',dpi=170)
