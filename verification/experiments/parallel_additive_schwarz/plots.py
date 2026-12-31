import csv,pathlib,sys
import matplotlib.pyplot as plt
p=pathlib.Path(sys.argv[1]);out=pathlib.Path(sys.argv[2]);out.mkdir(exist_ok=True)
s=list(csv.DictReader(open(p/'summary.csv')));c=list(csv.DictReader(open(p/'cost.csv')))
fig,ax=plt.subplots(1,2,figsize=(10,4),layout='constrained')
for method,label in [('cg','CG'),('ic0','IC0'),('s0w1','Schwarz overlap0'),('s1w1','Schwarz overlap1'),('s2w4','Schwarz overlap2')]:
 z=[r for r in s if r['mode']=='1' and r['method']==method]
 ax[0].loglog([int(r['nodes']) for r in z],[int(r['iterations']) for r in z],'-o',label=label)
 z=[r for r in c if r['id'].endswith('_1') and r['method']==method]
 ax[1].loglog([int(r['id'].split('_')[0])**2 for r in z],[int(r['peak'])/1e6 for r in z],'-o',label=label)
ax[0].set(xlabel='Unknowns',ylabel='CG iterations',title='Heterogeneous graph diffusion')
ax[1].set(xlabel='Unknowns',ylabel='Tracked peak allocation (MB)',title='Local-factor memory tradeoff')
for a in ax:a.grid(alpha=.3,which='both');a.legend(fontsize=7)
fig.suptitle('One-level additive Schwarz — numerical CPU fixture')
fig.savefig(out/'overlap.png',dpi=170);plt.close(fig)
fig,ax=plt.subplots(figsize=(6,4),layout='constrained')
for mode,label in [(0,'uniform'),(1,'heterogeneous')]:
 z=[next(r for r in c if r['id']==f'64_{mode}' and r['method']==m) for m in ['s1w1','s1w4','s1w8']]
 ax.plot([1,4,8],[float(r['us'])/1000 for r in z],'-o',label=label)
ax.set(xlabel='Actual CPU workers',ylabel='Measured O2 wall time (ms)',title='Persistent worker team, overlap1, 4096 unknowns')
ax.grid(alpha=.3);ax.legend();fig.savefig(out/'parallel.png',dpi=170)
