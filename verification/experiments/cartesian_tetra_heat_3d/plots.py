import csv,sys,statistics
from pathlib import Path
import numpy as np
import matplotlib;matplotlib.use('Agg')
import matplotlib.pyplot as plt
root=Path(sys.argv[1]);out=root/'plots';out.mkdir(exist_ok=True)
def read(p):return list(csv.DictReader(open(p)))
r=read(root/'probe-analysis/reference.csv');base=root/'probe/run';s=read(base/'summary.csv')
fig,ax=plt.subplots(figsize=(8,4.5),layout='constrained')
for kind,color,title in [('1','#167c73','Declared axial source'),('2','#345b88','Live optical Cartesian source')]:
 for skew,ls in [('0','-'),('1','--')]:
  z=[q for q in r if q['kind']==kind and q['skew']==skew]
  ax.loglog([int(q['N']) for q in z],[float(q['analytic_T_rms']) for q in z],'o'+ls,color=color,label=title+(' skew' if skew=='1' else ' regular'))
ax.set(title='Independent 1D conduction reference at native mesh nodes',xlabel='Tet-grid subdivisions per axis',ylabel='Temperature RMS difference (K)');ax.set_xticks([2,4,8],labels=['2','4','8']);ax.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter());ax.grid(alpha=.2,which='both');ax.legend(fontsize=8)
fig.savefig(out/'refinement.png',dpi=180);plt.close(fig)
case,=[q for q in s if q['N']=='8' and q['kind']=='0' and q['skew']=='1']
n=[q for q in read(base/'nodes.csv') if q['case']==case['case']];c=[q for q in read(base/'cells.csv') if q['case']==case['case']]
xyz=np.array([[float(q[k]) for k in 'xyz'] for q in n]);T=np.array([float(q['T_K']) for q in n]);tet=np.array([[int(q[k]) for k in ('n0','n1','n2','n3')] for q in c]);centers=xyz[tet].mean(axis=1);heat=np.array([float(q['q_W_m3']) for q in c])
fig=plt.figure(figsize=(11,5),layout='constrained');ax=fig.add_subplot(121,projection='3d');f=ax.scatter(centers[:,0],centers[:,1],centers[:,2],c=heat,s=5,cmap='viridis',alpha=.65);fig.colorbar(f,ax=ax,shrink=.55,label='W/m³');ax.set(title='Native tet cell-average heat',xlabel='x (m)',ylabel='y (m)',zlabel='z (m)')
ax=fig.add_subplot(122,projection='3d');f=ax.scatter(xyz[:,0],xyz[:,1],xyz[:,2],c=T-300,s=12,cmap='inferno',alpha=.8);fig.colorbar(f,ax=ax,shrink=.55,label='K');ax.set(title='Native P1 temperature rise',xlabel='x (m)',ylabel='y (m)',zlabel='z (m)')
fig.suptitle('Three-axis conservative mapping onto skewed tetrahedral grid')
fig.savefig(out/'fields.png',dpi=180);plt.close(fig)
fig,ax=plt.subplots(figsize=(8,4.5),layout='constrained')
for kind,color in [('0','#167c73'),('1','#7297af'),('2','#ba7c38')]:
 z=[q for q in r if q['kind']==kind];x=[int(q['N']) for q in z];y=[float(q['load_relative']) for q in z]
 ax.scatter(x,y,s=45,label=['3D declared','Axial declared','Optical'][int(kind)],color=color,alpha=.8)
ax.set(xlabel='Tet-grid subdivisions per axis',ylabel='Relative maximum nodal-load disagreement',title='Independent convex halfspace integration agreement',yscale='log');ax.set_xticks([2,4,8]);ax.grid(alpha=.2,which='both');ax.legend()
fig.savefig(out/'independent_loads.png',dpi=180);plt.close(fig)
