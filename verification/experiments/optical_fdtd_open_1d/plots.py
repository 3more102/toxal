import csv,math,sys
from pathlib import Path
import numpy as np
import matplotlib;matplotlib.use('Agg')
import matplotlib.pyplot as plt
root=Path(sys.argv[1]);out=root/'plots';out.mkdir(exist_ok=True)
def read(p):return list(csv.DictReader(open(p)))
s=read(root/'build-O2/run1/summary.csv');f=read(root/'build-O2/run1/fields.csv');h=read(root/'build-O2/run1/history.csv');r=read(root/'analysis/reference.csv')
plt.rcParams.update({'axes.spines.top':False,'axes.spines.right':False})
fig,ax=plt.subplots(figsize=(8.7,4.8),layout='constrained')
for C,color in [(.35,'#137c76'),(.7,'#27466b'),(.95,'#b87227')]:
 rr=[z for z in r if float(z['C'])==C and float(z['index'])==1.5 and float(z['yr'])==1.]
 p=[int(z['ppw']) for z in rr];v=[float(z['reflect_native']) for z in rr];ref=[float(z['reflect_packet_ref']) for z in rr]
 ax.loglog(p,v,'o-',label=f'C={C:g}',color=color);ax.scatter(p,ref,s=65,facecolors='none',edgecolors=color)
ax.set(title='Continuum-matched admittance: residual numerical reflection',xlabel='Points per wavelength',ylabel='Final / initial modified energy');ax.set_xticks([12,24,48],labels=['12','24','48']);ax.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter());ax.grid(alpha=.2,which='both');ax.legend();fig.savefig(out/'reflection_convergence.png',dpi=180);plt.close(fig)
fig,axes=plt.subplots(1,2,figsize=(10.5,4.5),layout='constrained')
for yr,color in [(0.,'#c65d42'),(.5,'#b78b40'),(1.,'#168778'),(2.,'#4277ae')]:
 q,=[z for z in s if int(z['ppw'])==24 and float(z['C'])==.7 and float(z['index'])==1.5 and float(z['admittance_ratio'])==yr]
 data=[z for z in h if z['case']==q['case']];initial=float(q['initial']);step=[int(z['step'])/int(q['steps']) for z in data]
 axes[0].plot(step,[float(z['energy'])/initial for z in data],'o-',ms=3,label=f'Y/n={yr:g}',color=color)
 axes[1].plot(step,[float(z['right'])/initial for z in data],'o-',ms=3,label=f'Y/n={yr:g}',color=color)
axes[0].set(title='Energy remaining in interval',xlabel='Normalized elapsed time',ylabel='Energy / initial');axes[1].set(title='Cumulative right-end removal',xlabel='Normalized elapsed time',ylabel='Removed / initial')
for ax in axes:ax.grid(alpha=.2);ax.legend(fontsize=8)
fig.savefig(out/'energy_ledger.png',dpi=180);plt.close(fig)
fig,axes=plt.subplots(2,1,figsize=(10,6.5),layout='constrained')
for yr,ax in [(0.,axes[0]),(1.,axes[1])]:
 q,=[z for z in s if int(z['ppw'])==24 and float(z['C'])==.7 and float(z['index'])==1.5 and float(z['admittance_ratio'])==yr]
 data=[z for z in f if z['case']==q['case']];x=np.array([int(z['i'])/24 for z in data])
 ax.plot(x,[float(z['E0']) for z in data],lw=1.1,color='#8092a1',label='Initial packet')
 ax.plot(x,[float(z['Efinal']) for z in data],lw=1.5,color='#137c76',label='Final native packet')
 ax.set(title=f'Y/n={yr:g}: '+('reflecting' if yr==0 else 'continuum matched'),xlabel='Distance / wavelength',ylabel='Electric field (normalized)');ax.grid(alpha=.2);ax.legend(fontsize=8)
fig.savefig(out/'pulse_comparison.png',dpi=180);plt.close(fig)
