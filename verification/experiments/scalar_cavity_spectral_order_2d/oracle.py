import sys,csv,math
from pathlib import Path
from collections import defaultdict
import numpy as np
from scipy.linalg import eigh
p=Path(sys.argv[1])
def table(name):
 with (p/(name+'.csv')).open() as f:return [{k:float(v) for k,v in x.items()} for x in csv.DictReader(f)]
nodes=defaultdict(dict)
for x in table('nodes'):nodes[int(x['n'])][int(x['node'])]=[x['x'],x['y']]
cells=defaultdict(list)
for x in table('cells'):cells[int(x['n']),int(x['case'])].append(x)
eigen=defaultdict(list)
for x in table('eigen'):eigen[int(x['n']),int(x['case'])].append(x)
fields=defaultdict(list)
for x in table('fields'):fields[int(x['n']),int(x['case']),int(x['mode'])].append(x['u'])
mat={};refs={}
for key,cs in cells.items():
 n,c=key;P=np.array(list(nodes[n].values()));L=np.ptp(P,axis=0).max();P=P/L
 free=np.flatnonzero((P[:,0]>0)&(P[:,0]<1)&(P[:,1]>0)&(P[:,1]<1))
 K=np.zeros((len(P),len(P)));M=K.copy()
 for e in cs:
  idx=[int(e[k]) for k in ['a','b','c']];pts=P[idx];A=np.column_stack([np.ones(3),pts]);area=abs(np.linalg.det(A))/2
  gradients=np.linalg.inv(A)[1:,:];K[np.ix_(idx,idx)]+=area*gradients.T@gradients
  M[np.ix_(idx,idx)]+=e['eps']*area*(np.ones((3,3))+np.eye(3))/12
 K=K[np.ix_(free,free)];M=M[np.ix_(free,free)]
 mat[key]=(K,M,free);refs[key]=eigh(K,M,eigvals_only=True)
counts=0;abstain=0;twop=0
for s in table('shifts'):
 key=int(s['n']),int(s['case']);lam=refs[key];shift=s['shift']
 assert s['negative']+s['positive']+s['unresolved']==len(lam)
 assert s['pivot1']+2*s['pivot2']==s['negative']+s['positive']
 twop+=int(s['pivot2'])
 if s['resolved']:
  assert s['negative']==sum(lam<shift),(key,s,lam)
  counts+=1
 else:
  # all abstentions in this fixture are deliberately near a mode
  assert min(abs(lam-shift))/max(abs(shift),1)<2e-9,(key,s,lam)
  abstain+=1
groups=defaultdict(list);num_group=0
for g in table('groups'):
 key=int(g['n']),int(g['case']);lam=refs[key];first=int(g['first']);count=int(g['count'])
 for side,shift in [('low',g['lower']),('high',g['upper'])]:
  if g[side+'_resolved']:
   assert g[side+'_neg']==sum(lam<shift),(key,g)
 expected=g['low_resolved'] and g['high_resolved'] and sum(lam<g['lower'])==first and sum(lam<g['upper'])==first+count
 assert bool(g['complete'])==bool(expected)
 groups[key,int(g['variant'])].append(bool(expected));num_group+=1
actions=table('actions');maximum=0
for x in actions:
 key=int(x['n']),int(x['case']);v=int(x['variant']);j=int(x['mode']);K,M,free=mat[key];vals=eigen[key]
 k=j+1 if v==1 else 1 if v==2 and j==2 else j
 z=np.asarray(fields[*key,k])[free];lam=vals[k]['lambda']
 if v==4 and j==0:lam*=1.02
 res=np.linalg.norm(K@z-lam*(M@z))/(np.linalg.norm(K@z)+abs(lam)*np.linalg.norm(M@z))
 diff=abs(res-x['residual']);maximum=max(maximum,diff);assert diff<2e-12
rows=[];accepted=0;max_orth_delta=0
for a in table('audit'):
 key=int(a['n']),int(a['case']);v=int(a['variant'])
 K,M,free=mat[key];vals=eigen[key]
 indexes=list(range(len(vals)))
 if v==1:indexes=indexes[1:]
 if v==2:indexes[2]=1
 if v==3:indexes=indexes[:2]
 X=np.column_stack([np.asarray(fields[*key,k])[free] for k in indexes])
 orth=np.max(np.abs(X.T@M@X-np.eye(len(indexes))))
 max_orth_delta=max(max_orth_delta,abs(orth-a['maxorth']));assert abs(orth-a['maxorth'])<1e-12
 assert bool(a['orthogonality'])==(orth<=1e-7)
 assert bool(a['boundary'])==(v!=5)
 expected=bool(eigen[key][0]['converged'] and a['residuals'] and a['orthogonality'] and a['boundary'] and all(groups[key,v]))
 assert bool(a['prefix'])==expected
 if a['prefix']:accepted+=1;assert v==0 or v==3
 if v in (1,2,4,5):assert not a['prefix']
 if v==3 and key[1]<2:assert not a['prefix']
 if v==0:
  exact=np.array([math.pi**2*(i*i+j*j)/2.5 for i in range(1,6) for j in range(1,6)])
  exact.sort();err=max(abs(refs[key][:6]/exact[:6]-1)) if key[1]==0 else float('nan')
  rows.append([*key,a['prefix'],err,len(refs[key])])
with (p/'independent.csv').open('w') as f:
 w=csv.writer(f);w.writerow(['n','case','prefix','max_first6_uniform_continuum_relative_error','dimension']);w.writerows(rows)
print('resolved shift counts',counts,'near-singular abstentions',abstain,'two-by-two pivots',twop,'groups checked',num_group,'action checks',len(actions),'max independent action delta',maximum,'accepted audits',accepted,'max independent Gram delta',max_orth_delta)
