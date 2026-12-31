import csv,sys
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
p=Path(sys.argv[1]);r=Path(sys.argv[2]);o=Path(sys.argv[3]);o.mkdir(exist_ok=True,parents=True)
s=list(csv.DictReader(open(p/'summary.csv')));t=list(csv.DictReader(open(p/'timing.csv')));m=list(csv.DictReader(open(p/'models.csv')))
ref=list(csv.DictReader(open(r/'reference.csv')))
f,axs=plt.subplots(1,2,figsize=(11,4.8),layout='constrained')
for rank,color,name in [(0,'#be6e30','Low ranks 2/3'),(1,'#008b80','High ranks 8/16')]:
 x=[];y=[];lab=[]
 for mm in m:
  model=int(mm['model'])
  if (model-1)%2!=rank:continue
  rr=[a for a in s if int(a['model'])==model and int(a['point'])<16]
  x.append(int(mm['N']));y.append(max(float(a['tres'])/float(a['trhs'])for a in rr));lab.append(sum(a['status']=='0'for a in rr))
 axs[0].semilogy(x,y,'o-',color=color,lw=2,label=name)
 axs[1].plot(x,np.array(lab)/16*100,'o-',color=color,lw=2,label=name)
axs[0].axhline(1e-3,ls='--',color='#596574',label='Thermal residual gate')
axs[0].set(title='Held-out worst thermal residual',xlabel='Cube subdivisions per axis',ylabel='Relative free residual',xticks=[4,6,8])
axs[1].set(title='Held-out acceptance (both residual gates)',xlabel='Cube subdivisions per axis',ylabel='Accepted (%)',xticks=[4,6,8],ylim=(-5,105))
for ax in axs:ax.grid(which='both',alpha=.25);ax.legend(fontsize=9)
f.suptitle('Toxal | Paired electrical and thermal reduced-basis verification',fontweight='bold',fontsize=14)
f.savefig(o/'heldout_acceptance.png',dpi=165);plt.close(f)
f,axs=plt.subplots(1,2,figsize=(11,4.8),layout='constrained')
for mod in [2,4,6]:
 rr=[a for a in ref if int(a['model'])==mod and int(a['point'])<16]
 n=int(next(a['N']for a in m if int(a['model'])==mod))
 axs[0].scatter([n]*len(rr),[float(a['rom_T_error'])for a in rr],s=24,alpha=.7,label=f'N={n}')
 tt=[a for a in t if int(a['model'])==mod and int(a['point'])<16]
 pred=np.median([float(a['seconds'])for a in tt if a['stage']=='predict'])
 full=np.median([float(a['seconds'])for a in tt if a['stage']=='full'])
 axs[1].scatter(n,pred,c='#008b80',s=65,label='Reduced + full residual' if mod==2 else '')
 axs[1].scatter(n,full,c='#466ca9',s=65,label='Full native solve' if mod==2 else '')
axs[0].set_yscale('log');axs[0].set(title='Accepted field error vs independent full FEM',xlabel='Cube subdivisions per axis',ylabel='Maximum nodal temperature-rise error (K)',xticks=[4,6,8]);axs[0].grid(which='both',alpha=.25)
axs[1].set_yscale('log');axs[1].set(title='Observed median online host time',xlabel='Cube subdivisions per axis',ylabel='Seconds per prediction',xticks=[4,6,8]);axs[1].grid(which='both',alpha=.25);axs[1].legend()
f.suptitle('Held-out numerical accuracy and host speed (not a certified state error)',fontweight='bold',fontsize=14)
f.savefig(o/'heldout_accuracy_cost.png',dpi=165);plt.close(f)
