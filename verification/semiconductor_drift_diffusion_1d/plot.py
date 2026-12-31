import csv,collections,sys
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
data=collections.defaultdict(lambda:collections.defaultdict(list))
for r in csv.reader(open(sys.argv[1])):data[int(r[1])][r[0]].append(r)
out=Path(sys.argv[2]);out.mkdir(exist_ok=True)
fig,ax=plt.subplots(1,2,figsize=(11.5,4.7),layout='constrained')
for i in [16,17,18]:
 g=data[i];bias=float(g['R'][0][5]);v=np.array([[float(a[k]) for k in [3,4,5,6]] for a in g['V']]);x=v[:,0]*1e6
 ax[0].plot(x,v[:,1],label=f'Right bias {bias:+.2f} V')
 ax[1].semilogy(x,v[:,2],label=f'n, {bias:+.2f} V')
 ax[1].semilogy(x,v[:,3],'--',label=f'p, {bias:+.2f} V')
ax[0].set(xlabel='x (µm)',ylabel='Electrostatic potential (V)',title='Steady coupled potential')
ax[1].set(xlabel='x (µm)',ylabel='Carrier density (m⁻³)',title='Positive electron and hole densities')
for a in ax:a.grid(True,alpha=.3);a.legend(fontsize=8)
fig.suptitle('Ideal 1D smooth p–n doping • native SG transport • no calibrated device claim')
fig.savefig(out/'carrier_profiles.png',dpi=180);plt.close(fig)
fig,ax=plt.subplots(1,2,figsize=(11.5,4.7),layout='constrained')
for bias in [-.15,.15]:
 rows=[g['R'][0] for g in data.values() if int(g['R'][0][2])==1 and float(g['R'][0][5])==bias]
 q=sorted((int(r[3]),float(r[18])) for r in rows);fine=q[-1][1]
 ax[0].loglog([a-1 for a,b in q[:-1]],[abs(b-fine) for a,b in q[:-1]],'o-',label=f'Right bias {bias:+.2f} V')
r=[g['R'][0] for g in data.values() if int(g['R'][0][2])==1 and int(g['R'][0][3])==129 and float(g['R'][0][4])==0 and g['R'][0][7]=='1']
q=sorted((float(a[5]),float(a[18])) for a in r)
ax[1].plot([a for a,b in q],[b for a,b in q],'o-');ax[1].set_yscale('symlog',linthresh=1e-4)
ax[0].set(xlabel='Mesh intervals',ylabel='Absolute current error vs 1025 nodes (A/m²)',title='Current convergence under refinement')
ax[1].set(xlabel='Right contact bias (V)',ylabel='Conventional current density (A/m²)',title='Ideal transport I–V samples')
ax[0].legend()
for a in ax:a.grid(True,which='both',alpha=.3)
fig.suptitle('Conservative SG steady transport • numerical verification only')
fig.savefig(out/'transport_convergence.png',dpi=180);plt.close(fig)
