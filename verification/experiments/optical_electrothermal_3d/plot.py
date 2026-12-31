import csv,sys
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
p=Path(sys.argv[1]);r=list(csv.DictReader(open(Path(sys.argv[2])/'reference.csv')));o=Path(sys.argv[3]);o.mkdir(exist_ok=True,parents=True)
colors=['#466ca9','#008b80','#bc6c29'];beta=[-.01,0.,.01]
f,axs=plt.subplots(1,2,figsize=(11,4.6),layout='constrained')
for b,col in zip(beta,colors):
 for skew in (0,1):
  a=[x for x in r if x['variant']=='0' and float(x['beta'])==b and x['skew']==str(skew)]
  axs[0].loglog([int(x['N'])for x in a],[float(x['continuum_T_RMS_K'])for x in a],'o-' if not skew else 's--',color=col,label=f'beta={b:g}, '+('skew' if skew else 'regular'),lw=2)
a=[x for x in r if x['variant']=='3']
axs[1].loglog([int(x['optical_n'])for x in a],[float(x['optical_continuum_error'])for x in a],'o-',lw=2,color='#008b80')
axs[0].set(title='Thermal/DC feedback mesh refinement',xlabel='Cube subdivisions per axis',ylabel='Temperature RMS vs continuum (K)',xticks=[2,4,8],xticklabels=['2','4','8'])
axs[1].set(title='Optical slab refinement, fixed thermal mesh',xlabel='Optical P1 slabs',ylabel='Max R/T/A absolute error',xticks=[16,32,64,128],xticklabels=['16','32','64','128'])
for ax in axs:ax.grid(which='both',alpha=.25)
axs[0].legend(fontsize=7)
f.suptitle('Toxal | Optical, DC and thermal numerical verification',fontweight='bold',fontsize=14)
f.savefig(o/'convergence.png',dpi=165);plt.close(f)
s=list(csv.DictReader(open(p/'summary.csv')));h=list(csv.DictReader(open(p/'history.csv')))
a=[x for x in s if x['variant']=='0' and x['N']=='8' and x['skew']=='0'];a.sort(key=lambda x:float(x['beta']))
fig,axs=plt.subplots(1,2,figsize=(11,4.6),layout='constrained')
x=np.arange(3);op=np.array([float(z['optical_W'])*1e6 for z in a]);j=np.array([float(z['joule_W'])*1e6 for z in a]);b=np.array([float(z['base_W'])*1e6 for z in a])
axs[0].bar(x,op,label='Fixed optical absorption',color='#008b80');axs[0].bar(x,j,bottom=op,label='DC Joule heating',color='#bc6c29');axs[0].bar(x,b,bottom=op+j,label='Base cell heat',color='#9b9fa8')
axs[0].set(title='Source ownership in common heat solve',ylabel='Generated power (μW)',xticks=x,xticklabels=[f'{float(z["beta"]):g}' for z in a],xlabel='Relative conductivity slope (1/K)');axs[0].legend(fontsize=8);axs[0].grid(axis='y',alpha=.25)
for z,col in zip(a,colors):
 if float(z['beta'])==0:continue
 hs=[q for q in h if q['id']==z['id']]
 axs[1].semilogy([int(q['iteration'])for q in hs],[float(q['temp_defect_K'])for q in hs],'o-',lw=2,color=col,label=f'beta={float(z["beta"]):g}/K')
axs[1].axhline(1e-6,color='#7b8190',ls='--',label='Temperature criterion')
axs[1].set(title='Unrelaxed fixed-point defect',xlabel='Iteration',ylabel='Temperature defect (K)');axs[1].grid(which='both',alpha=.25);axs[1].legend(fontsize=8)
fig.suptitle('Synthetic passive coupon | Separate powers and guarded feedback',fontweight='bold',fontsize=14)
fig.savefig(o/'ledger_feedback.png',dpi=165);plt.close(fig)
