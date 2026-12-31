import csv,pathlib,sys
import matplotlib.pyplot as plt
p=pathlib.Path(sys.argv[1]);out=pathlib.Path(sys.argv[2]);out.mkdir(exist_ok=True)
s=list(csv.DictReader(open(p/'summary.csv')));c=list(csv.DictReader(open(p/'cost.csv')))
fig,ax=plt.subplots(1,2,figsize=(10,4),layout='constrained')
for solver,ax0 in [('gmres',ax[0]),('bicgstab',ax[1])]:
 for pre,marker in [('jacobi','o'),('ilu0','s')]:
  for mode,line in [(0,'-'),(1,'--'),(2,':')]:
   z=[a for a in s if a['mode']==str(mode) and a['solver']==solver and a['preconditioner']==pre]
   xs=[int(a['nodes']) for a in z];ys=[int(a['iterations']) for a in z];ax0.loglog(xs,ys,linestyle=line,marker=marker,label=f'{pre}, case{mode}')
   for x,y,a in zip(xs,ys,z):
    if a['converged']=='0':ax0.scatter(x,y,s=100,marker='x',color='red',zorder=10);ax0.annotate('failed',(x,y),xytext=(-25,12),textcoords='offset points',fontsize=8)
 ax0.set(xlabel='Unknowns',ylabel='Krylov iterations',title=solver.upper());ax0.legend(fontsize=7);ax0.grid(alpha=.3,which='both')
fig.suptitle('Nonsymmetric synthetic advection-diffusion — true original residual gate')
fig.savefig(out/'iterations.png',dpi=170);plt.close(fig)
fig,ax=plt.subplots(1,2,figsize=(10,4),layout='constrained')
for solver in ['gmres','bicgstab']:
 for pre in ['jacobi','ilu0']:
  z=[a for a in c if a['id'].endswith('_2') and a['solver']==solver and a['preconditioner']==pre]
  x=[int(a['id'].split('_')[0])**2 for a in z];lab=f'{solver.upper()} / {pre}'
  ax[0].loglog(x,[float(a['us'])/1000 for a in z],'-o',label=lab)
  ax[1].loglog(x,[int(a['peak'])/1e6 for a in z],'-o',label=lab)
ax[0].set(xlabel='Unknowns',ylabel='Measured O2 time (ms)',title='Case2 heterogeneous high-advection')
ax[1].set(xlabel='Unknowns',ylabel='Tracked peak memory (MB)',title='Solver + preconditioner resources')
for a in ax:a.grid(alpha=.3,which='both');a.legend(fontsize=8)
fig.suptitle('Numerical CPU fixture; shared timing varies')
fig.savefig(out/'cost.png',dpi=170)
