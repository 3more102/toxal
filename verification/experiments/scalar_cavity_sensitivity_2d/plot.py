import csv,sys,math
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
q=Path(sys.argv[1]);out=Path(sys.argv[2]);out.mkdir(exist_ok=True,parents=True)
r=list(csv.DictReader(open(q/'reference.csv')));f=list(csv.DictReader(open(q/'finite_difference.csv')))
fig,ax=plt.subplots(1,3,figsize=(14,4.6))
a=[x for x in r if int(x['family'])==0];exact=-.2*math.pi**2*(1+1.4**2)/2
ax[0].loglog([int(x['N'])for x in a],[abs(float(x['centroid_derivative'])-exact)for x in a],'o-');ax[0].set_xlabel('Mesh subdivisions');ax[0].set_ylabel('Uniform continuum sensitivity error');ax[0].grid(alpha=.25)
a=[x for x in r if int(x['family'])==4]
for x in a:
 ax[1].plot(float(x['parameter']),float(x['centroid_derivative']),'o' if int(x['status'])==0 else 's',ms=8,color='C0' if int(x['status'])==0 else 'C1')
ax[1].plot([],[],'o',color='C0',label='Separated derivative');ax[1].plot([],[],'s',color='C1',label='Cluster centroid only')
ax[1].set_xlabel('Affine material parameter');ax[1].set_ylabel('Scaled eigenvalue derivative');ax[1].legend();ax[1].grid(alpha=.25)
for c,lab in [(4,'Separated'),(13,'Square cluster'),(18,'Repeated cluster')]:
 a=[x for x in f if int(x['case'])==c];ax[2].loglog([float(x['h'])for x in a],[float(x['projector_derivative_FD_error'])for x in a],'o-',label=lab)
ax[2].set_xlabel('Central difference step');ax[2].set_ylabel('Independent projector derivative error');ax[2].legend();ax[2].grid(alpha=.25)
fig.suptitle('Toxal | Scalar cavity sensitivity and cluster abstention\nFixed geometry, bounded dense discrete reference; not full Maxwell/physical')
fig.tight_layout();fig.savefig(out/'sensitivity_clusters.png',dpi=150);plt.close(fig)
