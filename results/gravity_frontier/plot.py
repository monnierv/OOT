from pathlib import Path
import subprocess
import sys

import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
import numpy as np

root=Path(__file__).resolve().parent


def read(path):
    return np.atleast_1d(np.genfromtxt(path,names=True,delimiter=","))


def save(fig,name):
    for kind in ("png","pdf"):
        fig.savefig(root/f"{name}.{kind}",dpi=235)
    plt.close(fig)


scans=[read(p) for p in sorted(root.glob("scan_*mW.csv"))]
if scans:
    columns=("outer_median","outer_inward","weak_k","contiguous_um")
    labels=("Outer median inward force (10⁻²⁴ N)","Outer inward directions (%)",
            "Weakest central stiffness (10⁻¹⁸ N/m)","Contiguous inward radius (µm)")
    factors=(1e24,100,1e18,1)
    fig, axes=plt.subplots(len(scans),len(columns),figsize=(14,3.3*len(scans)),
                          layout="constrained",squeeze=False)
    for col,(field,title,factor) in enumerate(zip(columns,labels,factors)):
        def values(d):
            x=d[field]*factor
            return np.where(d["stable"]==1,x,np.nan) if field=="weak_k" else x
        allvals=np.concatenate([values(d) for d in scans])
        lo,hi=np.nanmin(allvals),np.nanmax(allvals)
        for i,d in enumerate(scans):
            ax=axes[i,col]
            a,b=np.unique(d["angled_mW"]),np.unique(d["bare_kHz"])
            z=values(d).reshape(a.size,b.size)
            hm=ax.pcolormesh(b,a,z,shading="auto",vmin=lo,vmax=hi,cmap="viridis")
            ax.set(xlabel="Bare detuning (kHz)",ylabel=f'{d["displaced_mW"][0]:.0f} mW displaced\nAngled power (mW)')
            if i==0:
                ax.set_title(title,fontsize=10)
        fig.colorbar(hm,ax=axes[:,col],shrink=.8)
    save(fig,"gravity_heatmaps")

    fig,ax=plt.subplots(figsize=(7.6,5.3),layout="constrained")
    for d in scans:
        mask=d["stable"]==1
        ax.scatter(1e24*d["outer_median"][mask],1e18*d["weak_k"][mask],s=9,alpha=.4,
                   label=f'{d["displaced_mW"][0]:.0f} mW displaced')
    if (root/"pareto.csv").exists():
        f=read(root/"pareto.csv")
        ax.scatter(1e24*f["outer_median"],1e18*f["weak_k"],facecolors="none",
                   edgecolors="black",linewidths=.7,s=22,label="Pareto settings")
    ax.set(xlabel="Median net inward force at 250–350 µm (10⁻²⁴ N)",
           ylabel="Weakest equilibrium stiffness (10⁻¹⁸ N/m)")
    ax.axvline(0,color="grey",lw=.9)
    ax.legend()
    save(fig,"gravity_pareto")

maps=sorted(root.glob("force_g*.csv"))
if maps:
    fig,axes=plt.subplots(len(maps),2,figsize=(8.8,4*len(maps)),layout="constrained",squeeze=False)
    sets=[read(path) for path in maps]
    peak=max(np.hypot(d[f"{kind}_u_N"],d[f"{kind}_v_N"]).max()*1e24
             for d in sets for kind in ("sc","total"))
    floor=peak*1e-4
    for row,(path,d) in enumerate(zip(maps,sets)):
        x,y=np.unique(d["u_um"]),np.unique(d["v_um"])
        for col,kind in enumerate(("sc","total")):
            ax=axes[row,col]
            fu,fv=[d[f"{kind}_{axis}_N"].reshape(y.size,x.size)*1e24 for axis in ("u","v")]
            mag=np.hypot(fu,fv)
            hm=ax.pcolormesh(x,y,np.maximum(mag,floor),norm=LogNorm(floor,peak),cmap="viridis",
                             shading="auto",rasterized=True)
            ids=np.arange(3,x.size-3,7)
            idx=np.ix_(ids,ids)
            norm=np.where(mag[idx]>floor,mag[idx],np.nan)
            ax.quiver(x[ids],y[ids],12*fu[idx]/norm,12*fv[idx]/norm,color="white",
                      angles="xy",scale_units="xy",scale=1,width=.003)
            ax.set(aspect="equal",xlabel="u (µm)",ylabel="v (µm)",
                   title=path.stem.removeprefix("force_")+(" · scattering" if col==0 else " · total with gravity"))
    fig.colorbar(hm,ax=axes,label="Projected force (10⁻²⁴ N)",shrink=.85)
    save(fig,"force_maps")
if any(root.glob("*_series.csv")):
    subprocess.run([sys.executable,str(root.parent/"continuous_combined"/"plot.py"),
                    "--root",str(root),"--runs-only"],check=True)
