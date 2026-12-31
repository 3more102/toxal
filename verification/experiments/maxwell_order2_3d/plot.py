from pathlib import Path
import sys,csv
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
r=list(csv.DictReader(open(Path(sys.argv[1])/"cavity_reference.csv")))[:3]
n=np.arange(1,4)
e1=100*np.array([float(x['order1_frequency_error'])for x in r])
e2=100*np.array([float(x['order2_frequency_error'])for x in r])
f,axs=plt.subplots(1,2,figsize=(11,4.6),layout='constrained')
f.patch.set_facecolor('#f7f9fc')
ax=axs[0]
ax.semilogy(n,e1,'o-',lw=2.5,label='Native degree 1',color='#4b6eaf')
ax.semilogy(n[:2],e2[:2],'o-',lw=2.5,label='Native degree 2',color='#00988d')
ax.semilogy(n[1:],e2[1:],'--',lw=1.8,color='#00988d')
ax.semilogy(n[2:],e2[2:],'o',ms=8,mfc='white',mec='#00988d',mew=2,label='Degree 2, independent eigensolve')
ax.set(xticks=n,xlabel='Cube subdivisions per axis',ylabel='First-mode frequency error (%)',title='Closed unit-cube PEC cavity')
ax.grid(alpha=.25,which='both');ax.legend(fontsize=8,loc='best')
ax=axs[1];dofs=np.array([int(x['free'])for x in r])
ax.bar(n,dofs,color=['#00988d','#00988d','#b8c3d7'])
ax.axhline(512,ls='--',color='#ad6530',label='Native dense cap')
for i,d in zip(n,dofs):ax.text(i,d+16,str(d),ha='center',fontsize=10)
ax.set(xticks=n,xlabel='Cube subdivisions per axis',ylabel='Free degree-2 amplitudes',title='Reference solver scope');ax.grid(axis='y',alpha=.2);ax.legend(fontsize=8)
f.suptitle('Toxal | Higher-order H(curl) numerical verification',x=.02,ha='left',fontweight='bold',fontsize=15)
f.savefig(sys.argv[2],dpi=165)
