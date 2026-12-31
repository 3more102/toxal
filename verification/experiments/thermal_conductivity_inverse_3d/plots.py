import csv,pathlib,sys
import matplotlib.pyplot as plt
p=pathlib.Path(sys.argv[1]);out=pathlib.Path(sys.argv[2]);out.mkdir(exist_ok=True)
t=list(csv.DictReader(open(p/'trials.csv')));r=list(csv.DictReader(open(p/'oracle.csv')));h=list(csv.DictReader(open(p/'holdout.csv')))
fig,ax=plt.subplots(1,2,figsize=(10,4),layout='constrained')
for id,label in [('4_0','clean n4'),('8_0','clean n8'),('12_0','clean n12'),('8_2','noise, no prior'),('8_3','noise, prior λ=.01')]:
 z=[a for a in t if a['id']==id and a['accepted']=='1']
 ax[0].semilogy(range(len(z)),[max(float(a['J']),1e-23) for a in z],label=label)
 ax[1].plot([float(a['k0']) for a in z],[float(a['k1']) for a in z],label=label)
ax[0].set(xlabel='Accepted updates',ylabel='Objective',title='Strict accepted objective decrease')
ax[1].set(xlabel='Conductivity group 0',ylabel='Conductivity group 1',title='Box-constrained parameter paths')
ax[1].scatter([2],[6],marker='*',s=120,label='Synthetic truth',c='black')
for a in ax:a.grid(alpha=.3);a.legend(fontsize=7)
fig.suptitle('Synthetic two-layer conductivity inverse — local fits')
fig.savefig(out/'optimization.png',dpi=170);plt.close(fig)
fig,ax=plt.subplots(1,2,figsize=(10,4),layout='constrained')
ids=['8_0','8_1','8_2','8_3'];labels=['clean two states','source-free only','noise no prior','noise + prior']
z=[next(a for a in r if a['id']==i) for i in ids]
ax[0].bar([i-.17 for i in range(4)],[float(a['sigma_max']) for a in z],width=.34,label='σ max')
ax[0].bar([i+.17 for i in range(4)],[float(a['sigma_min']) for a in z],width=.34,label='σ min')
ax[0].set_yscale('log');ax[0].set_xticks(range(4),labels,rotation=20,ha='right');ax[0].legend();ax[0].set(ylabel='Weighted observation singular value',title='Rank-deficient source-free case')
for id,label in zip(ids,labels):
 y=[a for a in h if a['id']==id];ax[1].plot([float(a['x']) for a in y],[float(a['predicted'])-float(a['exact']) for a in y],'-o',ms=3,label=label)
ax[1].axhline(0,color='gray',ls=':');ax[1].set(xlabel='Axial coordinate',ylabel='Holdout prediction error (K)',title='Unseen source + boundary state');ax[1].legend(fontsize=8)
for a in ax:a.grid(alpha=.3)
fig.savefig(out/'identifiability_holdout.png',dpi=170)
