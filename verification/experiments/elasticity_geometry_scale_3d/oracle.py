"""Independent normalized affine-P1 isotropic elasticity reference (numpy/scipy).
All physical data is synthetic; binary scaling is a numerical stress test."""
import csv,sys,pathlib,collections
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve
from scipy.linalg import eigvalsh
d=pathlib.Path(sys.argv[1])
def group(file):
 out=collections.defaultdict(list)
 with (d/file).open() as f:
  for r in csv.DictReader(f):out[r["id"]].append(r)
 return out
def fl(rows,keys):return np.array([[float(r[k]) for k in keys] for r in rows])
def it(rows,keys):return np.array([[int(r[k]) for k in keys] for r in rows])
nr=group("nodes.csv");cr=group("cells.csv");fr=group("traction.csv");sr=group("summary.csv")
out=[]; cache={}
for key,rows in nr.items():
 meta=sr[key][0];nu=float(meta["nu"]);mode=int(meta["mode"]);n=int(meta["n"]);exp=int(meta["exponent"])
 x=fl(rows,"xyz");fixed=it(rows,["fx","fy","fz"]).astype(bool).ravel();u=fl(rows,["ux","uy","uz"]);reaction=fl(rows,["rx","ry","rz"]).ravel()
 cell=cr[key];c=it(cell,"abcd");q=x[c];vol=np.abs(np.linalg.det(q[:,1:]-q[:,:1]))/6
 g=np.linalg.inv(np.concatenate((np.ones((len(c),4,1)),q),axis=2))[:,1:,:]
 N=len(x)*3;mu=2000/(2*(1+nu));lam=2000*nu/((1+nu)*(1-2*nu))
 # Independent engineering shear B; constitutive tensor in tensor form.
 B=np.zeros((len(c),6,12))
 for a in range(4):
  gx,gy,gz=g[:,:,a].T; j=3*a
  B[:,0,j]=gx;B[:,1,j+1]=gy;B[:,2,j+2]=gz
  B[:,3,j]=gy;B[:,3,j+1]=gx
  B[:,4,j+1]=gz;B[:,4,j+2]=gy
  B[:,5,j]=gz;B[:,5,j+2]=gx
 C=np.zeros((6,6));C[:3,:3]=lam;C[np.arange(3),np.arange(3)]+=2*mu;C[np.arange(3,6),np.arange(3,6)]=mu
 local=vol[:,None,None]*np.einsum("tki,kl,tlj->tij",B,C,B)
 dof=(c[:,:,None]*3+np.arange(3)).reshape(len(c),12)
 A=coo_matrix((local.ravel(),(np.repeat(dof,12,axis=1).ravel(),np.tile(dof,(1,12)).ravel())),shape=(N,N)).tocsr()
 b=np.zeros(N)
 if mode==2:np.add.at(b,c.ravel()*3,np.repeat(vol*20/4,4))
 for r in fr[key]:
  f=np.array([int(r[k]) for k in "abc"]);t=np.array([float(r[k]) for k in ["tx","ty","tz"]])
  # normalized coordinates and traction already cancel binary scale
  area=np.linalg.norm(np.cross(x[f[1]]-x[f[0]],x[f[2]]-x[f[0]]))/2
  np.add.at(b,(3*f[:,None]+np.arange(3)).ravel(),np.tile(area*t/3,3))
 ref=np.zeros(N);exact=np.column_stack((.01*x[:,0],-.01*nu*x[:,1],-.01*nu*x[:,2]))
 if mode==2:exact[:,0]=.01*(x[:,0]-.5*x[:,0]**2)
 ref[fixed]=exact.ravel()[fixed];free=~fixed
 K=A[free][:,free];ref[free]=spsolve(K,b[free]-A[free][:,fixed]@ref[fixed])
 err=max(abs(ref-u.ravel()));assert err<1e-10,(key,err)
 strain=np.einsum("tij,tj->ti",B,ref[dof]);stress=strain@C.T
 tensor=strain.copy();tensor[:,3:]/=2
 native_strain=fl(cell,["exx","eyy","ezz","exy","eyz","exz"]);native_stress=fl(cell,["sxx","syy","szz","sxy","syz","sxz"])
 strainerr=float(np.max(abs(tensor-native_strain)));stresserr=float(np.max(abs(stress-native_stress)))
 forceerr=float(max(abs((A@ref-b)-reaction)))
 energy=float(.5*np.sum(vol*np.sum(strain*stress,axis=1)));energyerr=abs(energy-float(meta["energy_scaled"]))
 assert strainerr<1e-9 and stresserr<1e-6 and forceerr<1e-7 and energyerr<1e-9,(key,strainerr,stresserr,forceerr,energyerr)
 assert abs(reaction.reshape(-1,3).sum(axis=0)[0]+2.5)<1e-8
 if mode!=2:assert np.max(abs(u-exact))<1e-10
 # Analytical H1 strain error for body force: exact epsilon_xx=.01*(1-x); moments exact.
 mean=q[:,:,0].mean(axis=1);m2=(q[:,:,0].sum(axis=1)**2+(q[:,:,0]**2).sum(axis=1))/20
 if mode==2:
  a=.01-strain[:,0]; energy_norm=np.sqrt(np.sum(2000*vol*(a*a-.02*a*mean+.0001*m2+strain[:,1]**2+strain[:,2]**2)+1000*vol*np.sum(strain[:,3:]**2,axis=1)))
 else:energy_norm=0.
 cache_key=(n,mode)
 if cache_key not in cache:
  ev=eigvalsh(K.toarray());cache[cache_key]=ev[-1]/ev[0]
 out.append(dict(id=key,n=n,exponent=exp,mode=mode,nodes=len(x),cells=len(c),displacement_max_error=err,strain_max_error=strainerr,stress_max_error=stresserr,reaction_max_error=forceerr,energy_error=energyerr,energy_norm=energy_norm,nodal_rms=np.sqrt(np.mean((u-exact)**2)),condition=cache[cache_key]))
for exp in {-280,-260,0,260,280}:
 b=[r for r in out if r["exponent"]==exp and r["mode"]==2]
 if len(b)==3:assert b[0]["energy_norm"]>b[1]["energy_norm"]>b[2]["energy_norm"],b
with (d/"oracle.csv").open("w") as f:
 w=csv.DictWriter(f,fieldnames=list(out[0]));w.writeheader();w.writerows(out)
print("Independent sparse reference",len(out),"completed cases; max u",max(r["displacement_max_error"] for r in out),"max stress",max(r["stress_max_error"] for r in out),"max reaction",max(r["reaction_max_error"] for r in out))
