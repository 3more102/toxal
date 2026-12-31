import csv,pathlib,sys
import matplotlib.pyplot as plt
import numpy as np
d=pathlib.Path(sys.argv[1]);out=pathlib.Path(sys.argv[2]);out.mkdir(exist_ok=True)
nodes=list(csv.DictReader(open(d/'nodes.csv')));rows=list(csv.DictReader(open(d/'oracle.csv')))
fig,ax=plt.subplots(1,2,figsize=(10,4),layout='constrained')
for mode,name in [(0,'uniform'),(1,'two-layer / free tip'),(2,'two-layer / fixed tip + source')]:
 r=[x for x in nodes if x['id']==f'16_{mode}' and float(x['y'])==0 and float(x['z'])==0]
 r.sort(key=lambda x:float(x['x']));xx=np.array([float(x['x'])*1000 for x in r])
 ax[0].plot(xx,[float(x['T']) for x in r],'-o',ms=3,label=name)
 ax[1].plot(xx,[float(x['ux'])*1e6 for x in r],'-o',ms=3,label=name)
ax[0].set(xlabel='Axial position (mm)',ylabel='Temperature (K)',title='Native heat field')
ax[1].set(xlabel='Axial position (mm)',ylabel='Axial displacement (µm)',title='Native coupled elastic field')
for a in ax:a.grid(alpha=.3);a.legend(fontsize=8);a.axvline(10,color='gray',ls=':')
fig.suptitle('Stationary one-way thermal expansion — ideal synthetic coupon')
fig.savefig(out/'fields.png',dpi=170);plt.close(fig)
fig,ax=plt.subplots(figsize=(6,4),layout='constrained')
for mode,name in [(1,'free tip'),(2,'clamped tip + source')]:
 r=[a for a in rows if int(a['mode'])==mode]
 ax.loglog([int(a['n']) for a in r],[float(a['continuum_u_rms'])*1e9 for a in r],'-o',label=name)
ax.set(xlabel='Axial mesh divisions',ylabel='Nodal displacement RMS error (nm)',title='Convergence vs analytic layered continuum')
ax.grid(alpha=.3,which='both');ax.legend()
fig.savefig(out/'convergence.png',dpi=170)
