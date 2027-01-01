import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import csv
from matplotlib.ticker import ScalarFormatter
plt.rcParams.update({'svg.fonttype':'none','font.size':10,'axes.spines.right':False,'axes.spines.top':False})
fig,(a,b)=plt.subplots(1,2,figsize=(10,4),layout='constrained')
data=list(csv.DictReader(open('gen4_fem/reference.csv')))
for name,label,col in [('heated_plate','Heated plate','#204e83'),('electrostatic','Potential','#e37629'),('graded_diffusion','Graded diffusion','#078472')]:
 rows=[r for r in data if r['case']==name]
 a.loglog([int(r['n']) for r in rows],[float(r['centroid_rms']) for r in rows],'o-',label=label,color=col)
a.set_xticks([4,8,16,32,64]);a.xaxis.set_major_formatter(ScalarFormatter())
a.set(xlabel='Intervals per axis',ylabel='Centroid RMS error',title='P1 convergence on the unit square')
a.legend(frameon=False);a.grid(alpha=.2)
rows=list(csv.DictReader(open('gen4_ilu/results.csv')))
x=[int(r['iterations']) for r in rows[::2]]
y=[int(r['iterations']) for r in rows[1::2]]
b.plot([0,max(x)],[0,max(x)],'--',color='gray',label='Equal steps')
b.scatter(x,y,color='#078472',alpha=.65)
b.set(xlabel='One ILU sweep',ylabel='Two ILU sweeps',title='GMRES steps across 40 paired cases')
b.legend(frameon=False);b.grid(alpha=.2)
fig.savefig('comparison.svg')
