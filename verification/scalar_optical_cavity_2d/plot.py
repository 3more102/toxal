import csv,sys,collections
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.tri import Triangulation
from pathlib import Path
D=collections.defaultdict(lambda:collections.defaultdict(list))
for r in csv.reader(open(sys.argv[1])):D[int(r[1])][r[0]].append(r)
out=Path(sys.argv[3]);out.mkdir(exist_ok=True)
fig,axs=plt.subplots(2,4,figsize=(13,6),layout='constrained')
for row,id in enumerate([4,13]):
 g=D[id];r=g['R'][0];xy=np.array([[float(a[3]),float(a[4])] for a in g['N']])*1e6
 tri=np.array([[int(a[3]),int(a[4]),int(a[5])] for a in g['T']]);tri=Triangulation(xy[:,0],xy[:,1],tri)
 vals=np.zeros((len(xy),4))
 for a in g['V']:vals[int(a[3]),int(a[2])]=float(a[4])
 for i,ax in enumerate(axs[row]):
  v=vals[:,i]/np.max(abs(vals[:,i]));im=ax.tricontourf(tri,v,levels=np.linspace(-1,1,31),cmap='RdBu_r')
  ax.set_aspect('equal');ax.set_xlabel('x (µm)');ax.set_ylabel('y (µm)')
  if row==1:
   from matplotlib.patches import Rectangle
   ax.add_patch(Rectangle((.35,.25),.7,.5,fill=False,edgecolor='k',linestyle='--',linewidth=.8))
  ax.set_title(f'{"Uniform" if row==0 else "Dielectric insert"} | mode {i+1}\n{float(g["E"][i][5])/1e12:.2f} THz')
fig.colorbar(im,ax=axs.ravel().tolist(),label='Normalized scalar field (arbitrary sign)',shrink=.75)
fig.suptitle('Closed mathematical scalar cavities • native FEM Ritz fields • not measured device modes',fontsize=13)
fig.savefig(out/'cavity_modes.png',dpi=180);plt.close(fig)
metrics=list(csv.reader(open(sys.argv[2])));ns=np.array([int(a[3]) for a in metrics[:5]]);err=np.array([float(a[12]) for a in metrics[:5]])
fig,ax=plt.subplots(figsize=(7,4.8),layout='constrained');ax.loglog(ns,err,'o-',label='Native fundamental eigenvalue');ax.loglog(ns,err[0]*(ns[0]/ns)**2,'--',label='Reference O(h²)');ax.set_xlabel('Uniform subdivisions per side');ax.set_ylabel('Relative continuum eigenvalue error');ax.grid(True,which='both',alpha=.3);ax.legend();ax.set_title('Uniform closed square: P1 eigenvalue convergence')
fig.savefig(out/'cavity_convergence.png',dpi=180);plt.close(fig)
