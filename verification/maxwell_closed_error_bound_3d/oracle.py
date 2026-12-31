import csv,sys,os,collections
for key in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS"):os.environ[key]="1"
import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import spsolve,eigsh
from pathlib import Path
root=Path(sys.argv[1]);out=Path(sys.argv[2]);out.mkdir(parents=True,exist_ok=True)
table=lambda f:list(csv.DictReader(open(root/f)))
groups=lambda rows,key: {v:[r for r in rows if r[key]==v] for v in sorted(set(r[key]for r in rows))}
nodes=groups(table('nodes.csv'),'family');cells=groups(table('cells.csv'),'family');edges=groups(table('edges.csv'),'family');mat=groups(table('matrix.csv'),'family');cases=groups(table('summary.csv'),'family');fields=groups(table('fields.csv'),'case')
EIDX=[(0,1),(0,2),(0,3),(1,2),(1,3),(2,3)]
results=[];worst={'K':0.,'M':0.,'residual':0.,'known_solution':0.,'dmin':0.};matrix_entries=0;min_cert=1e300;max_diag=0.;min_tight=1e300;min_mass=1e300;max_ratio=0.
for family,vs in nodes.items():
 xy=np.array([[float(r[k])for k in ('x','y','z')]for r in vs]);ts=np.array([[int(r[k])for k in 'abcd']for r in cells[family]]);eps=np.array([float(r['eps'])for r in cells[family]]);mu=np.array([float(r['mu'])for r in cells[family]])
 ed=[(int(r['u']),int(r['v']))for r in edges[family]];idx={e:i for i,e in enumerate(ed)};n=len(ed);ne=len(ts)
 face=collections.Counter(tuple(sorted(t[j] for j in range(4)if j!=omit))for t in ts for omit in range(4));be={tuple(sorted((f[i],f[j])))for f,count in face.items()if count==1 for i in range(3)for j in range(i+1,3)}
 all_edges={tuple(sorted((t[i],t[j])))for t in ts for i,j in EIDX};assert ed==sorted(all_edges-be)
 coords=xy[ts];J=coords[:,1:,:]-coords[:,0:1,:];D=np.concatenate([np.ones((ne,4,1)),coords-coords[:,0:1,:]],axis=2);vol=np.abs(np.linalg.det(D))/6
 grad=np.linalg.inv(D)[:,1:,:].transpose(0,2,1);ids=np.array([[idx.get(tuple(sorted((t[i],t[j]))),-1)for i,j in EIDX]for t in ts]);sign=np.array([[1 if t[i]<t[j]else -1 for i,j in EIDX]for t in ts]);
 curl=np.stack([2*np.cross(grad[:,i],grad[:,j])*sign[:,a,None]for a,(i,j)in enumerate(EIDX)],axis=1)
 Kloc=(vol/mu)[:,None,None]*np.einsum('eid,ejd->eij',curl,curl);Mloc=np.zeros((ne,6,6));Dlo=np.zeros(n)
 for c in range(ne):
  for i in ids[c]:
   if i>=0:Dlo[i]+=eps[c]*vol[c]/(20*np.sum(J[c]**2))
 for a,(i,j)in enumerate(EIDX):
  for b,(k,l)in enumerate(EIDX):
   integ=lambda a,b:vol*(2 if a==b else 1)/20
   dot=lambda a,b:np.einsum('ed,ed->e',grad[:,a],grad[:,b])
   Mloc[:,a,b]=eps*sign[:,a]*sign[:,b]*(integ(i,k)*dot(j,l)-integ(i,l)*dot(j,k)-integ(j,k)*dot(i,l)+integ(j,l)*dot(i,k))
 ri=np.broadcast_to(ids[:,:,None],(ne,6,6));ci=np.broadcast_to(ids[:,None,:],(ne,6,6));take=(ri>=0)&(ci>=0)
 K=sp.coo_matrix((Kloc[take],(ri[take],ci[take])),shape=(n,n)).tocsr();M=sp.coo_matrix((Mloc[take],(ri[take],ci[take])),shape=(n,n)).tocsr()
 for name,A in [('K',K),('M',M)]:
  entries=[(int(r['row']),int(r['col']),float(r['value']))for r in mat[family]if r['matrix']==name];ii,jj,v=zip(*entries);native=sp.coo_matrix((v,(ii,jj)),shape=(n,n)).tocsr()
  worst[name]=max(worst[name],np.max(abs((native-A).data),initial=0)/np.max(abs(A.data)));matrix_entries+=A.nnz
 S=sp.diags(1/np.sqrt(Dlo));normalized=S@M@S
 mass_min=float(normalized.toarray()[0,0] if n==1 else eigsh(normalized,k=1,which='SA',v0=np.ones(n),tol=1e-10,return_eigenvectors=False)[0])
 min_mass=min(min_mass,mass_min);assert mass_min>=1-1e-9
 print('mesh',family,'DOF',n,'min mass relative to D',mass_min)
 for case in cases[family]:
  c=int(case['case']);base=c-(c-1)%4
  f=fields[str(base)];b=np.array([complex(float(r['load_re']),float(r['load_im']))for r in f]);x=np.array([complex(float(r['trial_re']),float(r['trial_im']))for r in f]);expected=np.array([complex(float(r['expected_re']),float(r['expected_im']))for r in f])
  k=float(case['frequency']);tau=float(case['loss']);A=(K-k*k*(1+1j*tau)*M).tocsc();u=spsolve(A,b);e=x-u;r=b-A@x;dual=float(np.sqrt(np.vdot(r,spsolve(M.tocsc(),r.real)+1j*spsolve(M.tocsc(),r.imag)).real));co=float(np.linalg.norm(e));m=float(np.sqrt(np.vdot(e,M@e).real));km=float(np.sqrt(np.vdot(e,(K+k*k*M)@e).real));rn=float(np.linalg.norm(r));dmin=float(case['dmin']);worst['dmin']=max(worst['dmin'],abs(dmin-min(Dlo))/min(Dlo))
  worst['residual']=max(worst['residual'],abs(float(case['residual'])-rn)/max(rn,1e-300));worst['known_solution']=max(worst['known_solution'],np.max(abs(u-expected)))
  ul=float(case['dual_upper']);ll=float(case['dual_lower']);dl=float(case['diag_dual'])
  cb,mb,kb=(float(case[x0])for x0 in ('coef_bound','m_bound','km_bound'))
  assert ll<=dual*(1+1e-8) and ul>=dual*(1-1e-8) and ul<=dl*(1+1e-12),(family,c,ll,dual,ul)
  assert cb>=co*(1-1e-8) and mb>=m*(1-1e-8) and kb>=km*(1-1e-8),(family,c,cb/co,mb/m,kb/km)
  min_cert=min(min_cert,cb/co,mb/m,kb/km);max_diag=max(max_diag,dl/dual)
  if int(case['steps'])==100:min_tight=min(min_tight,ul/dual);max_ratio=max(max_ratio,ul/dual)
  results.append(dict(case=c,family=family,dof=n,frequency=k,loss=tau,steps=int(case['steps']),dual=dual,native_lower=ll,native_upper=ul,diag_upper=dl,co_error=co,co_bound=cb,m_error=m,m_bound=mb,km_error=km,km_bound=kb,minimum_mass_ratio=mass_min))
assert worst['K']<1e-11 and worst['M']<1e-11 and worst['residual']<1e-8 and worst['dmin']<1e-10
with open(out/'reference.csv','w')as f:
 w=csv.DictWriter(f,fieldnames=results[0].keys());w.writeheader();w.writerows(results)
print('cases',len(results),'independent matrix entries',matrix_entries,'worst',worst,'min mass lower ratio',min_mass,'min state bound ratio',min_cert,'max diagonal dual overestimate',max_diag,'100-step dual ratio min/max',min_tight,max_ratio)
