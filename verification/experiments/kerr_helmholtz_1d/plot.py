import csv,sys
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
r=list(csv.DictReader(open(Path(sys.argv[1])/'reference.csv')));p=Path(sys.argv[2]);o=Path(sys.argv[3]);o.mkdir(exist_ok=True,parents=True)
labels=['Matched analytic slab','Uniform mismatched slab','Two-layer coupon','Nonuniform mesh, asymmetric leads'];colors=['#00877d','#4668a8','#b76b26','#955b9c']
f,axs=plt.subplots(1,2,figsize=(12,4.65),layout='constrained')
for i,(label,color) in enumerate(zip(labels,colors)):
 a=[x for x in r if x['variant']=='0' and int(x['family'])==i and float(x['scale'])==1.]
 axs[0].loglog([int(x['n'])for x in a],[float(x['native_continuum_E_RMS'])for x in a],'o-',color=color,lw=2,label=label)
 axs[1].loglog([int(x['n'])for x in a],[float(x['field_vs_independent_FE_max'])for x in a],'o-',color=color,lw=2,label=label)
axs[0].set(title='Continuous nonlinear shooting comparison',xlabel='P1 cells',ylabel='Normalized E RMS error')
axs[1].set(title='Independent discrete FEM agreement',xlabel='P1 cells',ylabel='Max normalized E difference')
for ax in axs:ax.grid(which='both',alpha=.25);ax.legend(fontsize=8)
f.suptitle('Toxal | Self-consistent scalar Kerr Helmholtz numerical verification',fontweight='bold',fontsize=14)
f.savefig(o/'mesh_convergence.png',dpi=165);plt.close(f)
summary=list(csv.DictReader(open(p/'summary.csv')))
stages=list(csv.DictReader(open(p/'stages.csv')))
bench=list(csv.DictReader(open(p/'benchmark.csv')))
f,axs=plt.subplots(1,3,figsize=(14,4.4),layout='constrained')
for i,label in enumerate(labels):
 a=[x for x in summary if x['variant']=='0' and int(x['family'])==i and int(x['n'])==128]
 axs[0].plot([float(x['scale'])for x in a],[float(x['R'])for x in a],'o-',color=colors[i],label=label,lw=2)
axs[0].set(title='Normalized Kerr parameter sweep',xlabel='Coefficient scale',ylabel='Native reflectance');axs[0].legend(fontsize=7);axs[0].grid(alpha=.25)
s=[x for x in stages if x['case']=='52'];accepted=[x for x in s if x['status']=='0'];failed=[x for x in s if x['status']!='0']
axs[1].plot([int(x['attempt'])+1 for x in s],[float(x['fraction'])for x in s],ls='--',lw=1,color='#8294a8')
axs[1].scatter([int(x['attempt'])+1 for x in accepted],[float(x['fraction'])for x in accepted],c='#00877d',s=60,label='Accepted')
axs[1].scatter([int(x['attempt'])+1 for x in failed],[float(x['fraction'])for x in failed],c='#b84240',marker='x',s=65,label='Rejected')
axs[1].set(title='Forced retry and recovery',xlabel='Continuation attempt',ylabel='Attempted coefficient fraction',ylim=(0,1.08));axs[1].legend(fontsize=8);axs[1].grid(alpha=.25)
ns=sorted(set(int(x['n'])for x in bench))
med=[np.median([float(x['seconds'])for x in bench if int(x['n'])==n])for n in ns]
axs[2].loglog(ns,med,'o-',color='#4668a8',lw=2,label='Native median, 5 runs')
axs[2].set(title='Observed CPU cost',xlabel='P1 cells',ylabel='Wall time (s)');axs[2].legend(fontsize=8);axs[2].grid(which='both',alpha=.25)
f.suptitle('Bounded continuation, parameter sensitivity and host cost (simulation only)',fontweight='bold',fontsize=14)
f.savefig(o/'continuation_cost.png',dpi=165);plt.close(f)
