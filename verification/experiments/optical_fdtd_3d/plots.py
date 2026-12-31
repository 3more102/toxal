import csv,sys
from pathlib import Path
import numpy as np
import matplotlib;matplotlib.use('Agg')
import matplotlib.pyplot as plt
root=Path(sys.argv[1]);out=root/'plots';out.mkdir(exist_ok=True)
def read(p):return list(csv.DictReader(open(p)))
ref=read(root/'analysis/reference.csv')
fig,axes=plt.subplots(1,2,figsize=(10.6,4.6),layout='constrained')
for C,color in [(0.45,'#137c76'),(.9,'#335d8c')]:
 z=[r for r in ref if r['geom']=='0' and float(r['C'])==C and float(r['eps'])==2.25 and float(r['mx'])==1.]
 axes[0].loglog([int(r['N']) for r in z],[float(r['relative_frequency_error']) for r in z],'o-',color=color,label=f'C={C:g}')
 for g,ls in [('0','-'),('1','--')]:
  z=[r for r in ref if r['geom']==g and float(r['C'])==C and float(r['eps'])==2.25 and float(r['mx'])==2.]
  axes[1].loglog([int(r['N']) for r in z],[float(r['relative_frequency_error']) for r in z],'o'+ls,color=color,label=('cube' if g=='0' else 'rect.')+f', C={C:g}')
axes[0].set_title('Diagonal mode (1,1,1)\nBoth geometries coincide')
axes[1].set_title('Oblique mode (2,−1,1)')
for ax in axes:
 ax.set(xlabel='Cells per axis',ylabel='Relative frequency error')
 ax.set_xticks([8,16,32],labels=['8','16','32']);ax.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter());ax.grid(alpha=.2,which='both');ax.legend(fontsize=8)
fig.suptitle('3D vector Yee phase dispersion under refinement')
fig.savefig(out/'dispersion.png',dpi=180);plt.close(fig)
v=(root/'build-O2/run1/vector_mode.vtk').read_text().splitlines();n=32
tags=['Ex_edge','Ey_edge','Ez_edge','Gx_face','Gy_face','Gz_face'];arrays=[]
for tag in tags:
 i=v.index(f'SCALARS {tag} double 1')+2;arrays.append(np.array(list(map(float,v[i:i+n**3]))).reshape(n,n,n))
fig,axes=plt.subplots(2,3,figsize=(11,7),layout='constrained')
for a,(ax,q,title) in enumerate(zip(axes.ravel(),arrays,tags)):
 im=ax.imshow(q[n//2,:,:],cmap='RdBu_r',origin='lower',vmin=-max(abs(q.min()),abs(q.max())),vmax=max(abs(q.min()),abs(q.max())))
 ax.set(title=title.replace('_',' ')+' — z index 16',xlabel='x index',ylabel='y index');fig.colorbar(im,ax=ax,shrink=.7)
fig.suptitle('Native 3D periodic Yee mode: six staggered component slices (index anchors)')
fig.savefig(out/'six_fields.png',dpi=180);plt.close(fig)
s=read(root/'build-O2/run1/summary.csv');t=read(root/'build-O2/run1/timing.csv')
stats={n:[] for n in [8,16,32]}
for r,v in zip(s,t):stats[int(r['N'])].append(int(v['cell_steps'])/float(v['seconds'])/1e6)
fig,ax=plt.subplots(figsize=(8,4.5),layout='constrained')
ax.boxplot([stats[n] for n in (8,16,32)],tick_labels=['8³','16³','32³'],patch_artist=True,boxprops=dict(facecolor='#a6cec8'))
ax.set(title='Observed native vector-update throughput (O2 host run)',ylabel='Million cell-time steps per second',xlabel='Periodic volume');ax.grid(axis='y',alpha=.2)
fig.savefig(out/'throughput.png',dpi=180);plt.close(fig)
