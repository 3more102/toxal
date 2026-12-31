import csv,sys
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
p=Path(sys.argv[1]);o=Path(sys.argv[2]);o.mkdir(exist_ok=True,parents=True)
r=list(csv.DictReader(open(p/'summary.csv')))
names=['Split baseline','Unshifted CPML','Shifted CPML'];colors=['#526eac','#00867c','#cb772d']
f,axs=plt.subplots(1,2,figsize=(11.5,4.7),layout='constrained')
for a,angle in enumerate([45,70]):
 ax=axs[a]
 for m in range(3):
  rr=[x for x in r if int(x['angle'])==angle and int(x['method'])==m and int(x['thick'])==int(x['ppw'])]
  ax.semilogy([int(x['ppw'])for x in rr],[float(x['energy_final_fraction'])for x in rr],'o-',lw=2,label=names[m],color=colors[m])
 ax.set(title=f'{angle}° nominal phase incidence',xlabel='Cells per reference wavelength',ylabel='Remaining field-energy proxy / initial',xticks=[8,12,16])
 ax.grid(which='both',alpha=.23);ax.legend(fontsize=8)
f.suptitle('Passive optical boundary verification | one-wavelength collars (CFL, material varied)',fontweight='bold',fontsize=14)
f.savefig(o/'energy_refinement.png',dpi=165);plt.close(f)
f,axs=plt.subplots(1,2,figsize=(11.5,4.7),layout='constrained')
angles=np.arange(3);w=.24
for m in range(3):
 rr=[x for x in r if int(x['ppw'])==8 and int(x['thick'])==16 and int(x['method'])==m]
 rr.sort(key=lambda x:int(x['angle']))
 axs[0].bar(angles+(m-1)*w,[max(1e-18,float(x['monitor_reflection_fraction']))for x in rr],w,label=names[m],color=colors[m])
 axs[1].bar(angles+(m-1)*w,[max(1e-18,float(x['forward_diff_flux_integral'])/float(x['incident_flux_integral']))for x in rr],w,label=names[m],color=colors[m])
for ax,title in zip(axs,['Backward signed residual flux','Forward signed residual flux']):
 ax.set_yscale('log');ax.set(title=title,xticks=angles,xticklabels=['0°','45°','70°'],xlabel='Nominal phase incidence',ylabel='Monitor residual flux / incident flux')
 ax.grid(axis='y',which='both',alpha=.22);ax.legend(fontsize=8)
f.suptitle('Monitor directional proxy | 8 ppw, two-wavelength collars (not total reflectance)',fontweight='bold',fontsize=13)
f.savefig(o/'directional_flux.png',dpi=165);plt.close(f)
r=list(csv.DictReader(open(p/'late.csv')))
f,ax=plt.subplots(figsize=(8,4.6),layout='constrained')
for i in range(1,4):
 row=[x for x in r if int(x['id'])==i]
 ax.semilogy([int(x['step'])for x in row],[float(x['total_relative'])for x in row],'o-',lw=2,label=f'CFL={float(row[0]["C"]):.2f}, eps={float(row[0]["eps"]):g}',color=colors[i-1])
ax.set(title='All-axis CPML | 6,000-step illustrative stability history',xlabel='Time steps',ylabel='Remaining field-only energy proxy / initial');ax.grid(which='both',alpha=.25);ax.legend()
f.savefig(o/'late_time.png',dpi=165);plt.close(f)
if len(sys.argv)>3:
 r=list(csv.DictReader(open(Path(sys.argv[3])/'summary.csv')))
 f,ax=plt.subplots(figsize=(8,4.6),layout='constrained')
 for m in [1,2]:
  rr=[x for x in r if int(x['method'])==m]
  ax.semilogy([int(x['ppw'])for x in rr],[float(x['monitor_reflection_fraction'])for x in rr],'o-',lw=2,label=names[m],color=colors[m])
 ax.set(title='Fixed-material, fixed temporal-rate normal incidence',xlabel='Cells per reference wavelength',ylabel='Backward signed residual flux / incident',xticks=[8,12,16])
 ax.grid(which='both',alpha=.25);ax.legend()
 f.savefig(o/'controlled_refinement.png',dpi=165);plt.close(f)
