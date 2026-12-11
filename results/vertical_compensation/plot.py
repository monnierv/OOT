from pathlib import Path
import subprocess
import sys

import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
import numpy as np

study_root=Path(__file__).resolve().parent
root=Path(sys.argv[1]).resolve() if len(sys.argv)>1 else study_root
powers=(206,309,412)


def read(path):
    return np.atleast_1d(np.genfromtxt(path,names=True,delimiter=","))


def save(fig,name):
    for ext in ("png","pdf"):
        fig.savefig(root/f"{name}.{ext}",dpi=220)
    plt.close(fig)


if (root/"initial.csv").exists():
    initial=read(root/"initial.csv")
    fig,ax=plt.subplots(2,3,figsize=(12,7),layout="constrained",sharex=True,sharey="row")
    weights=2.79
    for i,d in enumerate(powers):
        path=root/f"vertical_{d}.csv"
        if not path.exists():
            continue
        q=read(path)
        for e in (0,.05,.10,.15,.20,.25):
            p=q[np.isclose(q["imbalance"],e)]
            label=f"{100*e:.0f}%"
            ax[0,i].plot(p["z_um"],p["bias_N"]*1e24,label=label)
            ax[1,i].plot(p["z_um"],p["total_N"]*1e24,label=label)
        ax[0,i].axhline(weights,color="0.4",ls=":",lw=1)
        ax[1,i].axhline(0,color="0.4",lw=.8)
        ax[0,i].set_title(f"{d} mW displaced")
        ax[1,i].set_xlabel("Cartesian cooling z (µm)")
    ax[0,0].set_ylabel("Added radiation pressure (10⁻²⁴ N)")
    ax[1,0].set_ylabel("Net vertical force (10⁻²⁴ N)")
    if ax[0,0].lines:
        ax[0,0].legend(ncol=2,fontsize=8)
    save(fig,"vertical_force_profiles")

    fig,ax=plt.subplots(2,2,figsize=(9,6.4),layout="constrained",sharex=True)
    columns=("sag_um","k1","outer_median_N","outer_min_N")
    labels=("Equilibrium displacement (µm)","Weakest stiffness (10⁻¹⁸ N/m)",
            "Outer median inward force (10⁻²⁴ N)","Outer weakest inward force (10⁻²⁴ N)")
    for d in powers:
        q=initial[initial["displaced_mW"]==d]
        for axs,k,factor,label in zip(ax.flat,columns,(1,1e18,1e24,1e24),labels):
            axs.plot(q["imbalance"]*100,q[k]*factor,label=f"{d} mW")
            if k in ("sag_um","k1"):
                good=q["stable"]==1
                axs.scatter(q["imbalance"][good]*100,q[k][good]*factor,s=10)
            axs.set(ylabel=label,xlabel="Vertical cooling imbalance (%)")
    ax[0,0].legend()
    ax[1,1].axhline(0,color="0.4",lw=.8)
    save(fig,"reference_imbalance_sweep")


if (root/"coarse.csv").exists():
    rows=read(root/"coarse.csv")
    old=np.concatenate([read(f) for f in (study_root.parent/"gravity_frontier").glob("scan_*mW.csv")])
    fields=("outer_median_N","outer_fraction","k1","contiguous_um")
    old_fields=("outer_median","outer_inward","weak_k","contiguous_um")
    factors=(1e24,100,1e18,1)
    labels=("Outer median inward force (10⁻²⁴ N)","Outer inward directions (%)",
            "Weakest stiffness (10⁻¹⁸ N/m)","Contiguous inward radius (µm)")
    # Show the preset that maximizes contiguous radius at each optical setting.
    # Break ties by the weakest outer force, then by the weakest stiffness.
    optical={}
    for row in rows:
        k=tuple(row[x] for x in ("displaced_mW","angled_mW","bare_kHz"))
        if row["stable"]!=1:
            continue
        score=(row["contiguous_um"],row["outer_min_N"],row["k1"])
        if k not in optical or score>optical[k][0]:
            optical[k]=(score,row)
    fig,ax=plt.subplots(3,4,figsize=(14,9),layout="constrained")
    for column,(field,old_field,factor,label) in enumerate(zip(fields,old_fields,factors,labels)):
        old_vals=old[old_field] if field!="k1" else old[old_field][old["stable"]==1]
        vmin,vmax=np.nanmin(old_vals)*factor,np.nanmax(old_vals)*factor
        for i,d in enumerate(powers):
            t=rows[rows["displaced_mW"]==d]
            a,b=np.unique(t["angled_mW"]),np.unique(t["bare_kHz"])
            values=np.full((a.size,b.size),np.nan)
            for j,aa in enumerate(a):
                for k,bb in enumerate(b):
                    entry=optical.get((d,aa,bb))
                    if entry is not None:
                        values[j,k]=entry[1][field]*factor
            image=ax[i,column].pcolormesh(b,a,values,shading="auto",cmap="viridis",vmin=vmin,vmax=vmax)
            ax[i,column].set(xlabel="Bare detuning (kHz)",ylabel=f"{d} mW displaced\nAngled power (mW)")
            if i==0:
                ax[i,column].set_title(label,fontsize=10)
        fig.colorbar(image,ax=ax[:,column],shrink=.8)
    save(fig,"compensated_heatmaps")

    from radius_lines import plot_radius_lines
    plot_radius_lines(root)

maps=sorted(root.glob("force_v*.csv"))
if maps:
    fig,ax=plt.subplots(len(maps),2,figsize=(9,4*len(maps)),layout="constrained",squeeze=False)
    fields=[read(p) for p in maps]
    maximum=max(np.hypot(d[f"{k}_u_N"],d[f"{k}_v_N"]).max()*1e24 for d in fields for k in ("sc","total"))
    floor=maximum*1e-4
    for i,(path,d) in enumerate(zip(maps,fields)):
        x,y=np.unique(d["u_um"]),np.unique(d["v_um"])
        for j,k in enumerate(("sc","total")):
            u,v=[d[f"{k}_{a}_N"].reshape(y.size,x.size)*1e24 for a in ("u","v")]
            mag=np.hypot(u,v)
            pm=ax[i,j].pcolormesh(x,y,np.maximum(mag,floor),norm=LogNorm(floor,maximum),
                                  cmap="viridis",shading="auto",rasterized=True)
            ids=np.arange(3,x.size-3,7)
            ij=np.ix_(ids,ids)
            length=np.where(mag[ij]>floor,mag[ij],np.nan)
            ax[i,j].quiver(x[ids],y[ids],12*u[ij]/length,12*v[ij]/length,color="white",
                           angles="xy",scale_units="xy",scale=1,width=.003)
            ax[i,j].set(aspect="equal",xlabel="u (µm)",ylabel="v (µm)",
                        title=path.stem.removeprefix("force_")+(" · scattering" if j==0 else " · total"))
    fig.colorbar(pm,ax=ax,label="Projected force (10⁻²⁴ N)")
    save(fig,"force_maps")

if any(root.glob("*_series.csv")):
    subprocess.run([sys.executable,str(study_root.parent/"continuous_combined"/"plot.py"),
                    "--root",str(root),"--runs-only"],check=True)
