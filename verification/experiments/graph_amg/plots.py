import csv,pathlib,sys
import matplotlib.pyplot as plt
p=pathlib.Path(sys.argv[1]);out=pathlib.Path(sys.argv[2]);out.mkdir(exist_ok=True)
s=list(csv.DictReader(open(p/'summary.csv')));c=list(csv.DictReader(open(p/'cost.csv')));r=list(csv.DictReader(open(p/'oracle.csv')))
fig,ax=plt.subplots(1,2,figsize=(10,4),layout='constrained')
for method,label in [('cg','CG'),('ic0','IC(0) CG'),('amg','Graph AMG CG')]:
 z=[a for a in s if a['mode']=='1' and a['method']==method]
 ax[0].loglog([int(a['nodes']) for a in z],[int(a['iterations']) for a in z],'-o',label=label)
 z=[a for a in c if a['id'].endswith('_1') and a['method']==method]
 ax[1].loglog([int(a['id'].split('_')[0])**2 for a in z],[int(a['peak'])/1e6 for a in z],'-o',label=label)
ax[0].set(xlabel='Unknown count',ylabel='Native solver iterations',title='Heterogeneous permuted diffusion graph')
ax[1].set(xlabel='Unknown count',ylabel='Tracked peak allocation (MB)',title='Solve + hierarchy / factor memory')
for a in ax:a.grid(alpha=.3,which='both');a.legend(fontsize=8)
fig.suptitle('Scalar graph solver comparison — numerical fixture, CPU only')
fig.savefig(out/'methods.png',dpi=170);plt.close(fig)
fig,ax=plt.subplots(figsize=(6,4),layout='constrained')
z=[a for a in r if a['mode']=='0']
ax.loglog([int(a['n']) for a in z],[float(a['continuum_rms']) for a in z],'-o')
ax.set(xlabel='Grid divisions',ylabel='Nodal RMS discretization error',title='Manufactured sine continuum convergence')
ax.grid(alpha=.3,which='both');fig.savefig(out/'convergence.png',dpi=170)
