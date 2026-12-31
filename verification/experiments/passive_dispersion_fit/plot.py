import csv,sys
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from pathlib import Path
data=list(csv.DictReader(open(sys.argv[1])))
out=Path(sys.argv[2]);out.mkdir(parents=True,exist_ok=True)
labels=['Mixed broad','Narrow band','Shifted holdout','Noisy broad','Excluded strength','Iteration limit','Debye separated','Debye near-coincident']
fig,ax=plt.subplots(1,2,figsize=(13,5),layout='constrained')
for i in range(8):
 q=[r for r in data if int(r['variant'])==i];a=max(float(r['training_rms']) for r in q);b=max(float(r['heldout_rms']) for r in q);c=min(float(r['smallest_largest_singular_ratio'])for r in q)
 ax[0].bar(i-.18,a,.36,color='#237d9c',label='Training' if i==0 else None);ax[0].bar(i+.18,b,.36,color='#d98d36',label='Held-out' if i==0 else None)
 ax[1].bar(i,c,.64,color='#2b8b80' if int(q[0]['status'])==0 else '#b24b55')
ax[0].axhline(1e-3,ls='--',color='gray',label='RMS threshold');ax[1].axhline(1e-6,ls='--',color='gray',label='Rank threshold')
for a in ax:
 a.set_yscale('log');a.set_xticks(range(8),labels,rotation=35,ha='right');a.grid(axis='y',alpha=.25);a.legend()
ax[0].set_ylabel('Weighted complex RMS');ax[1].set_ylabel('Smallest / largest weighted-J singular value')
ax[0].set_title('Low training error is not enough');ax[1].set_title('Near-coincident poles: deficient rank')
fig.suptitle('Synthetic passive finite spectra — local fit qualification only',fontweight='bold')
fig.savefig(out/'qualification.png',dpi=150);fig.savefig(out/'qualification.pdf')
