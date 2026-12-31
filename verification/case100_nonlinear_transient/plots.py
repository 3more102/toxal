from pathlib import Path
import csv,sys,numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
raw=Path(sys.argv[1]);ref=Path(sys.argv[2]);out=Path(sys.argv[3]);out.mkdir(exist_ok=True)
rows=list(csv.DictReader(open(raw/"steps.csv")));m=list(csv.DictReader(open(ref/"metrics.csv")))
laws=["constant","capacity","combined"];colors=["#165dab","#b25014","#148067"]
fig,ax=plt.subplots(1,2,figsize=(13,5),constrained_layout=True)
for law,color in zip(laws,colors):
 r=[z for z in rows if z["law"]==law and z["nx"]=="32" and z["dt"]=="0.5"]
 t=np.array([0]+[float(z["time_s"]) for z in r]);peak=np.array([300]+[float(z["peak_K"]) for z in r])
 f=np.load(ref/f"{law}_512.npz")
 ax[0].plot(t,peak,color=color,label=f"{law} native")
 ax[0].plot(f["time"],300+np.max(f["theta"],axis=0),":",color=color,label=f"{law} reference")
 storage=np.r_[0,np.cumsum([float(z["physical_storage_J"]) for z in r])]
 ax[1].plot(t,storage,color=color,label=f"{law} stored")
ax[0].axvspan(0,20,color="#d6e3ec",alpha=.3);ax[0].set(xlabel="Time (s)",ylabel="Sampled peak T (K)",title="Transient thermal response")
ax[1].axvspan(0,20,color="#d6e3ec",alpha=.3);ax[1].set(xlabel="Time (s)",ylabel="Cumulative enthalpy change (J)",title="Physical storage: native audited")
for a in ax:a.grid(alpha=.2);a.legend(fontsize=8)
fig.suptitle("Case 100 | Internal finite heat pulse; 3D native FEM, assumed constitutive laws")
fig.savefig(out/"pulse_response.png",dpi=170);plt.close(fig)
fig,ax=plt.subplots(1,2,figsize=(12,5),constrained_layout=True)
for law,color in zip(laws,colors):
 a=sorted([z for z in m if z["law"]==law and z["dt"]=="0.5"],key=lambda z:int(z["nx"]))
 b=sorted([z for z in m if z["law"]==law and z["nx"]=="32"],key=lambda z:float(z["dt"]))
 ax[0].plot([int(z["nx"]) for z in a],[float(z["same_dt_BE_spatial_rms_K"]) for z in a],"-o",color=color,label=law)
 ax[1].plot([float(z["dt"]) for z in b],[float(z["time_space_lumped_rms_K"]) for z in b],"-o",color=color,label=law)
ax[0].set(xlabel="Longitudinal mesh divisions",ylabel="Same-step FVM spatial RMS (K)",title="Mesh sweep, dt=0.5 s",yscale="log")
ax[1].set(xlabel="Time step (s)",ylabel="Time-space RMS (K)",title="Time sweep, nx=32",yscale="log")
for a in ax:a.grid(alpha=.2);a.legend()
fig.suptitle("Native FEM versus independent refined numerical reference; no physical measurements")
fig.savefig(out/"refinement.png",dpi=170);plt.close(fig)
