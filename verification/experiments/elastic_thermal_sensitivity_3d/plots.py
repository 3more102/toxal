import csv,pathlib,sys,numpy as np
import matplotlib.pyplot as plt
d=pathlib.Path(sys.argv[1]);out=pathlib.Path(sys.argv[2]);out.mkdir(exist_ok=True)
n=list(csv.DictReader(open(d/'nodes.csv')));c=list(csv.DictReader(open(d/'cells.csv')));o=list(csv.DictReader(open(d/'oracle.csv')))
n=[r for r in n if r['id']=='16_1'];c=[r for r in c if r['id']=='16_1'];x=np.array([float(r['x']) for r in n])
cx=x[np.array([[int(r[k]) for k in 'abcd'] for r in c])].mean(axis=1)
fig,ax=plt.subplots(1,2,figsize=(9,3.8),layout='constrained')
ax[0].scatter(cx,[float(r['dT']) for r in c],s=5,alpha=.5);ax[1].scatter(cx,[float(r['da']) for r in c],s=5,alpha=.5,color='#bf5b17')
ax[0].set(xlabel='Cell centroid x (m)',ylabel='dJ / d(ΔT)',title='Cell temperature sensitivity')
ax[1].set(xlabel='Cell centroid x (m)',ylabel='dJ / dα',title='Cell expansion sensitivity')
for a in ax:a.grid(alpha=.3);a.axvline(.5,ls=':',c='gray')
fig.suptitle('Ideal layered elastic coupon — native adjoint (1536 tetrahedra)')
fig.savefig(out/'sensitivities.png',dpi=170);plt.close(fig)
r=[a for a in o if a['mode']=='1']
fig,ax=plt.subplots(figsize=(6,4),layout='constrained')
ax.loglog([int(a['n']) for a in r],[abs(float(a['J'])-float(a['exact_J'])) for a in r],'-o')
ax.set(xlabel='Axial divisions',ylabel='Absolute J error (m)',title='Convergence vs independent layered continuum')
ax.grid(alpha=.3,which='both');fig.savefig(out/'convergence.png',dpi=170)
