import csv,sys
from pathlib import Path
import numpy as np
import matplotlib;matplotlib.use('Agg')
import matplotlib.pyplot as plt
root=Path(sys.argv[1]);out=root/'plots';out.mkdir(exist_ok=True)
def read(p):return list(csv.DictReader(open(p)))
base=root/'build-O2/run1';s=read(base/'summary.csv');hist=read(base/'history.csv');corner=read(base/'corner.csv')
fig,axes=plt.subplots(1,2,figsize=(11,4.7),layout='constrained')
for angle,ax in enumerate(axes):
 for width,color in [(1,'#4277ae'),(2,'#178374')]:
  for C,ls in [(.6,'-'),(.85,'--')]:
   r=[z for z in s if int(z['angle'])==angle and int(z['thick'])==width*int(z['ppw']) and float(z['C'])==C]
   ax.loglog([int(z['ppw']) for z in r],[float(z['final_difference_relative']) for z in r],'o'+ls,color=color,label=f'{width}λ, C={C:g}')
 ax.set(title='Normal incidence' if angle==0 else 'Oblique packet (transverse periodic)',xlabel='Axial points per wavelength',ylabel='Interior difference energy / initial')
 ax.set_xticks([8,12,16],labels=['8','12','16']);ax.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter());ax.grid(alpha=.2,which='both');ax.legend(fontsize=8)
fig.suptitle('Finite PML numerical error against an outgoing discrete-wave reference')
fig.savefig(out/'pml_reflection.png',dpi=180);plt.close(fig)
fig,axes=plt.subplots(1,2,figsize=(10.6,4.5),layout='constrained')
for thickness,color in [(0,'#b85b47'),(4,'#bd8c37'),(6,'#168878')]:
 z=[r for r in corner if int(r['thickness'])==thickness]
 for ax,key,lab in zip(axes,['energy_relative','interior_relative'],['Total energy proxy / initial','Interior energy proxy / initial']):
  ax.semilogy([int(r['step']) for r in z],[float(r[key]) for r in z],'o-',ms=4,color=color,label=f'{thickness} cells')
  ax.set(xlabel='Yee steps',ylabel=lab);ax.grid(alpha=.2,which='both');ax.legend()
fig.suptitle('All-axis corner packet: long-time residual and collar thickness')
fig.savefig(out/'corner_decay.png',dpi=180);plt.close(fig)
samples=read(base/'samples.csv');fig,axes=plt.subplots(2,1,figsize=(10,6.3),layout='constrained')
for angle,ax in enumerate(axes):
 r,=[z for z in s if int(z['ppw'])==12 and int(z['angle'])==angle and float(z['C'])==.85 and int(z['thick'])==24]
 for st,color,txt in [(0,'#8195aa','Initial'),(1,'#b67a2d','Before arrival'),(2,'#158377','After interaction')]:
  z=[row for row in samples if row['case']==r['case'] and int(row['stage'])==st];ax.plot([int(x['i'])/12 for x in z],[float(x['Ez']) for x in z],lw=1.1,color=color,label=txt)
 ax.axvspan(0,2,color='#8ac4c4',alpha=.15);ax.axvspan(int(r['nx'])/12-2,int(r['nx'])/12,color='#8ac4c4',alpha=.15)
 ax.set(title='Normal packet' if angle==0 else 'Oblique packet, y=0 sample',xlabel='x / wavelength',ylabel='Native Ez');ax.grid(alpha=.2);ax.legend(fontsize=8)
fig.suptitle('Native split-field PML packet attenuation; shaded collars')
fig.savefig(out/'packets.png',dpi=180);plt.close(fig)
