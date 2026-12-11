"""Static displaced OOT comparison plots."""
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent
COLORS = ("#aa312f","#255faa","#247458")
LABELS = {"original": "Original", "retuned_original": "Original geometry · retuned",
          "improved": "60° roll", "tilted_candidate": "Rolled and tilted"}
plt.rcParams.update({"font.size": 11, "axes.spines.top": False, "axes.spines.right": False,
                     "pdf.fonttype": 42})


def save(fig, name):
    fig.savefig(ROOT/f"{name}.png",dpi=250)
    fig.savefig(ROOT/f"{name}.pdf")
    plt.close(fig)


def field_profiles(profiles):
    fig, axs = plt.subplots(2,3,figsize=(12,6.2),layout="constrained",sharex=True)
    for i in range(3):
        for tag,label,color in (("original","Original","#2368a0"),("improved","60° roll","#b75422"),("tilted_candidate","Rolled and tilted","#805893")):
            data=profiles[(profiles.geometry==tag)&(profiles.axis==f"SVD{i+1}")]
            axs[0,i].plot(data.displacement_um,data.principal_B_uT,color=color,label=label)
            axs[1,i].plot(data.displacement_um,data.gradient_T_m,color=color,label=label)
        axs[0,i].set_title(f"Singular direction {i+1}")
        axs[1,i].set_xlabel("Displacement (µm)")
    axs[0,0].set_ylabel("Field along left singular vector (µT)")
    axs[1,0].set_ylabel("Projected derivative (T/m)")
    axs[0,0].legend(frameon=False)
    for ax in axs.flat:
        ax.grid(alpha=.17)
    save(fig,"principal_profiles")

    fig, axs = plt.subplots(3,3,figsize=(12,8.5),layout="constrained",sharex=True)
    for i,tag in enumerate(("original","improved","tilted_candidate")):
        for j,axis in enumerate("xyz"):
            ax=axs[i,j]
            data=profiles[(profiles.geometry==tag)&(profiles.axis==axis)]
            for k,color in enumerate(COLORS,1):
                ax.plot(data.displacement_um,data[f"pair{k}_Bx_uT"],color=color,lw=1,
                        label=f"Pair {k}")
            ax.plot(data.displacement_um,data.Bx_uT,color="black",lw=1.7,label="Sum")
            ax.set_title(f"{LABELS[tag]} · along {axis}")
            ax.grid(alpha=.17)
            if j==0:
                ax.set_ylabel("Cooling-frame Bₓ (µT)")
            if i==2:
                ax.set_xlabel("Displacement (µm)")
    axs[0,0].legend(frameon=False)
    save(fig,"pair_contributions")


def force_maps(data):
    fig, axs = plt.subplots(len(LABELS),3,figsize=(12,13),layout="constrained")
    data["magnitude"]=1e24*np.hypot(data.Fu_N,data.Fv_N)
    limit=data.magnitude.max()
    scale=40e24/limit
    for row,tag in enumerate(LABELS):
        for col,plane in enumerate(("xy","xz","yz")):
            ax=axs[row,col]
            d=data[(data.geometry==tag)&(data.plane==plane)]
            u=d.u_um.unique()
            v=d.v_um.unique()
            shape=(len(v),len(u))
            z=d.magnitude.to_numpy().reshape(shape)
            hm=ax.pcolormesh(u,v,z,vmin=0,vmax=limit,cmap="viridis",shading="auto")
            i=np.arange(2,len(u)-2,6)
            ids=np.ix_(i,i)
            ax.quiver(u[i],v[i],scale*d.Fu_N.to_numpy().reshape(shape)[ids],
                      scale*d.Fv_N.to_numpy().reshape(shape)[ids],color="white",
                      angles="xy",scale_units="xy",scale=1,pivot="mid",width=.003)
            ax.set(xlabel=f"{plane[0]} (µm)",ylabel=f"{plane[1]} (µm)",aspect="equal",
                   xlim=(-200,200),ylim=(-200,200))
            if col==1:
                ax.set_title(LABELS[tag])
    fig.colorbar(hm,ax=axs,label="Projected scattering force (10⁻²⁴ N)",shrink=.82)
    save(fig,"scattering_force_maps")


def shells(data):
    fig,axs=plt.subplots(1,2,figsize=(10,4),layout="constrained")
    for (tag,label),color in zip(LABELS.items(),("#666666","#2368a0","#b75422","#805893")):
        d=data[data.geometry==tag]
        axs[0].plot(d.radius_um,100*d.inward_and_damped_fraction,"o-",ms=4,color=color,label=label)
        axs[1].plot(d.radius_um,1e24*d.worst_z_inward_N,"o-",ms=4,color=color,label=label)
    axs[0].set_ylabel("Inward and radially damped directions (%)")
    axs[1].set_ylabel("Weaker of ±z restoring forces (10⁻²⁴ N)")
    axs[1].axhline(0,color=".5",lw=.8)
    for ax in axs:
        ax.set_xlabel("Distance from equilibrium (µm)")
        ax.grid(alpha=.17)
    axs[0].legend(frameon=False,fontsize=9)
    save(fig,"restoring_region")


if __name__ == "__main__":
    field_profiles(pd.read_csv(ROOT/"profiles.csv"))
    force_maps(pd.read_csv(ROOT/"force_maps.csv"))
    shells(pd.read_csv(ROOT/"shells.csv"))
