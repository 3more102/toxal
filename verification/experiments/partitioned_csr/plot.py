import csv,sys
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
p=Path(sys.argv[1]);scale=Path(sys.argv[2]);out=Path(sys.argv[3]);out.mkdir(exist_ok=True,parents=True)
r=list(csv.DictReader(open(p)));fig,ax=plt.subplots(1,2,figsize=(12,4.8))
for shuffle,label in [(0,'Natural numbering'),(1,'Shuffled numbering')]:
 for parts in [4,16]:
  a=[q for q in r if int(q['shuffled'])==shuffle and int(q['partitions'])==parts and int(q['workers'])==1 and int(q['input'])==0]
  ax[0].loglog([int(q['side'])**2 for q in a],[int(q['ghost'])for q in a],'o-',label=f'{label}, P={parts}')
ax[0].set_xlabel('Grid rows');ax[0].set_ylabel('Unique directed ghost value copies');ax[0].legend();ax[0].grid(alpha=.25)
for shuffle,label in [(0,'Natural'),(1,'Shuffled')]:
 rows=[];rss=[]
 for parts in [1,4,16]:
  q=next(csv.DictReader(open(scale/f's{shuffle}-p{parts}.csv')));rows.append(q)
  txt=(scale/f's{shuffle}-p{parts}.time.txt').read_text();rss.append(float(txt.split('max_child_rss_kib=')[1].strip())/1024)
 ax[1].plot([1,4,16],[float(q['payload'])/2**20 for q in rows],'o-',label=f'{label} logical payload')
 ax[1].plot([1,4,16],rss,'x--',label=f'{label} process RSS')
ax[1].set_xlabel('Partitions (65,536 rows)');ax[1].set_ylabel('MiB');ax[1].legend();ax[1].grid(alpha=.25)
fig.suptitle('Toxal | In-process CPU owner/ghost locality and memory\nLogical communication copies, not MPI/network measurements')
fig.tight_layout();fig.savefig(out/'partition_locality.png',dpi=150);plt.close(fig)
