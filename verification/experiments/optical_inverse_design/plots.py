import csv,sys,statistics
from pathlib import Path
import numpy as np
import matplotlib;matplotlib.use('Agg')
import matplotlib.pyplot as plt
root=Path(sys.argv[1]);out=root/'plots';out.mkdir(exist_ok=True)
def read(p):return list(csv.DictReader(open(p)))
a=root/'build-O2/run1';s=read(a/'summary.csv');z=read(a/'spectrum.csv');h=read(a/'history.csv');d=read(a/'design.csv')
fig,axes=plt.subplots(1,2,figsize=(10.7,4.5),layout='constrained')
for ax,id,title in [(axes[0],'7','4-layer, 450–750nm'),(axes[1],'10','4-layer, 500–700nm')]:
 r=[q for q in z if q['case']==id and q['kind']=='dense'];q=[q for q in z if q['case']==id and q['kind']=='train'];held=[q for q in z if q['case']==id and q['kind']=='heldout']
 ax.plot([float(x['wavelength_m'])*1e9 for x in r],[100*float(x['initial_R']) for x in r],color='#8b9caf',lw=2,label='Initial')
 ax.plot([float(x['wavelength_m'])*1e9 for x in r],[100*float(x['final_R']) for x in r],color='#137e73',lw=2,label='Optimized')
 ax.scatter([float(x['wavelength_m'])*1e9 for x in q],[100*float(x['final_R']) for x in q],s=18,facecolors='none',edgecolors='#137e73',label='Training')
 ax.scatter([float(x['wavelength_m'])*1e9 for x in held],[100*float(x['final_R']) for x in held],s=13,color='#da913a',label='Held-out')
 ax.set(title=title,xlabel='Wavelength (nm)',ylabel='Reflectance (%)');ax.grid(alpha=.2);ax.legend(fontsize=8)
fig.suptitle('Native constrained transparent-stack inverse design')
fig.savefig(out/'heldout_spectra.png',dpi=180);plt.close(fig)
fig,axes=plt.subplots(1,2,figsize=(11,4.5),layout='constrained')
for id,color in [('10','#138578'),('11','#c48338'),('16','#9a71bd'),('18','#4277ae')]:
 r=[q for q in h if q['case']==id];ss=next(q for q in s if q['case']==id)
 axes[0].semilogy([int(q['accepted_iteration']) for q in r],[float(q['objective']) for q in r],lw=1.5,color=color,label=f'case {id}: {ss["status"]}')
 axes[1].semilogy([int(q['accepted_iteration']) for q in r],[max(1e-16,float(q['projected_inf'])) for q in r],lw=1.5,color=color,label=f'case {id}')
axes[1].axhline(1e-8,color='#6d7681',ls='--',label='Stopping tolerance')
axes[0].set(xlabel='Accepted iteration',ylabel='Weighted training reflectance',title='Monotonic accepted objective')
axes[1].set(xlabel='Accepted iteration',ylabel='Projected gradient ∞-norm',title='Stationarity versus capped cases')
for ax in axes:ax.grid(alpha=.2);ax.legend(fontsize=8)
fig.savefig(out/'convergence.png',dpi=180);plt.close(fig)
fig,ax=plt.subplots(figsize=(8,4.5),layout='constrained');N=[8,32,128,512];runs=[root/x for x in ('build-O2/run1','build-O2/run2','build-O1/run1','build-O1/run2')]
for field,color,name in [('analytic_s','#157f76','Analytic gradient'),('finite_diff_s','#718ca7','Central FD of native solver')]:
 vals=[];lo=[];hi=[]
 for n in N:
  times=[float(next(r for r in read(p/'benchmark.csv') if int(r['layers'])==n)[field]) for p in runs];v=statistics.median(times);vals.append(v);lo.append(v-min(times));hi.append(max(times)-v)
 ax.errorbar(N,vals,yerr=[lo,hi],fmt='o-',color=color,label=name,capsize=4)
ax.set(xscale='log',yscale='log',title='Native full-gradient work: observed host timing',xlabel='Layer count',ylabel='Seconds / 12 gradient evaluations');ax.set_xticks(N,labels=[str(n) for n in N]);ax.grid(alpha=.2,which='both');ax.legend()
fig.savefig(out/'gradient_cost.png',dpi=180);plt.close(fig)
