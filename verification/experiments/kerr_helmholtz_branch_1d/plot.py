import csv,sys
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
p=Path(sys.argv[1]);o=Path(sys.argv[2]);out=Path(sys.argv[3]);out.mkdir(exist_ok=True,parents=True)
pts=list(csv.DictReader(open(p/'points.csv')));f=list(csv.DictReader(open(p/'fields.csv')));fold=list(csv.DictReader(open(o/'folds.csv')));roots=list(csv.DictReader(open(o/'three_roots.csv')))
last={};idx={}
for a in f:
 key=(int(a['case']),int(a['point']))
 last[key]=complex(float(a['re']),float(a['im']))
fig,ax=plt.subplots(1,2,figsize=(12,4.8))
for case,N in [(1,16),(3,32),(4,64),(5,96)]:
 q=[a for a in pts if int(a['case'])==case];xx=[float(a['fraction'])for a in q]
 tr=[abs(last[(case,int(a['point']))])**2 for a in q]
 ax[0].plot(xx,tr,'o-' if N==96 else '-',ms=2,label=f'{N} cells')
ax[0].set_xlabel("Normalized Kerr coefficient fraction");ax[0].set_ylabel("Normalized transmission");ax[0].grid(alpha=.3);ax[0].legend()
rr=[r for r in roots if int(r['N'])==96];ax[0].scatter([.7]*3,[float(r['transmission'])for r in rr],c='black',marker='x',s=60,label='Independent roots')
for j in [0,1,2]:
 q=[a for a in roots if int(a['branch'])==j];ax[1].loglog([int(a['N'])for a in q],[float(a['continuum_RMS'])for a in q],'o-',label=f'Local root {j+1}')
ax[1].set_xlabel("FEM cells");ax[1].set_ylabel("Discrete root vs ODE shooting RMS");ax[1].grid(alpha=.3);ax[1].legend()
fig.suptitle("Toxal | Bounded normalized scalar Kerr local branch tracing\nMathematical multiple roots; no physical or dynamic stability assertion")
fig.tight_layout();fig.savefig(out/'local_branches.png',dpi=150);plt.close(fig)
