from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
import numpy as np

root = Path(__file__).resolve().parent
plt.rcParams.update({"font.size": 11, "axes.spines.top": False, "axes.spines.right": False})


def read(stem, kind):
    return np.genfromtxt(root / f"{stem}_{kind}.csv", delimiter=",", names=True)


def save(fig, stem):
    for suffix in ("png", "pdf"):
        fig.savefig(root / f"{stem}.{suffix}", dpi=240)
    plt.close(fig)


for test, control in (("capture", "Displaced only"), ("retention", "Angled only")):
    stems = [f"{test}_combined", f"{test}_control"]
    if not all((root / f"{stem}_force.csv").exists() for stem in stems):
        continue
    names = ("Combined", control)
    colors = ("#216b96", "#b45325")
    fig, axes = plt.subplots(4, 1, sharex=True, figsize=(8.2, 9), layout="constrained")
    for stem, name, color in zip(stems, names, colors):
        d = read(stem, "series")
        if test == "capture":
            axes[0].plot(d["time_ms"], d["ever_entered"], color=color, label=f"{name} · entered")
        else:
            axes[0].plot(d["time_ms"], d["sustained_after_entry"], color=color, label=f"{name} · sustained")
        axes[0].plot(d["time_ms"], d["inside"], "--", color=color, label=f"{name} · inside")
        axes[0].plot(d["time_ms"], d["escaped"], ":", color=color, label=f"{name} · escaped")
        for ax, col in zip(axes[1:], ("T_uK", "centered_um", "radius_um")):
            ax.plot(d["time_ms"], d[f"active_{col}"], color=color, label=name)
            ax.plot(d["time_ms"], d[f"inside_{col}"], "--", color=color, alpha=.8)
    axes[0].legend(fontsize=9, ncol=2)
    axes[0].set_ylabel("Atoms (%)")
    axes[1].set_ylabel("Temperature (µK)")
    axes[1].set_title("Solid: active atoms   ·   Dashed: atoms inside", fontsize=10)
    axes[2].set_ylabel("Centered RMS (µm)")
    axes[3].set_ylabel("RMS from origin (µm)")
    axes[3].set_xlabel("Time after activation (ms)")
    axes[3].set_xlim(0,100)
    fig.suptitle(f"Combined OOT · {test}")
    save(fig, f"{test}_timeseries")

    fig, axes = plt.subplots(2, 2, figsize=(10, 7.4), layout="constrained")
    for column, (stem, name) in enumerate(zip(stems, names)):
        d = read(stem, "paths")
        for i in np.unique(d["atom"]):
            path = d[d["atom"] == i]
            line, = axes[1,column].plot(path["time_ms"],path["r_um"],lw=1)
            axes[0,column].plot(path["u_um"],path["v_um"],lw=.85,color=line.get_color())
            axes[0,column].scatter(path["u_um"][0],path["v_um"][0],s=12,color=line.get_color())
        axes[0,column].set(title=name,xlabel="u (µm)",ylabel="v (µm)",aspect="equal",
                           xlim=(-500,500) if test=="capture" else (-125,125),
                           ylim=(-500,500) if test=="capture" else (-125,125))
        axes[1,column].set(xlabel="Time (ms)",ylabel="Distance from origin (µm)",xlim=(0,100),ylim=(0,1000))
        if test=="capture":
            axes[1,column].axhline(40,color="black",ls=":",lw=.8)
    fig.suptitle("Matched trajectories · eight prespecified atom indices")
    save(fig,f"{test}_trajectories")

    fig, axes = plt.subplots(1,2,figsize=(10,4.8),sharex=True,sharey=True,layout="constrained")
    maps=[read(stem,"force") for stem in stems]
    peak=max(np.hypot(d["Fu_N"],d["Fv_N"]).max()*1e24 for d in maps)
    floor=peak*1e-4
    for ax,name,d in zip(axes,names,maps):
        u,v=np.unique(d["u_um"]),np.unique(d["v_um"])
        fu,fv=(d[key].reshape(v.size,u.size)*1e24 for key in ("Fu_N","Fv_N"))
        magnitude=np.hypot(fu,fv)
        image=ax.pcolormesh(u,v,np.maximum(magnitude,floor),cmap="viridis",norm=LogNorm(floor,peak),
                            shading="auto",rasterized=True)
        indices=np.arange(5,len(u)-5,12)
        sl=np.ix_(indices,indices)
        norm=np.where(magnitude[sl]>=floor,magnitude[sl],np.nan)
        ax.quiver(u[indices],v[indices],17*fu[sl]/norm,17*fv[sl]/norm,color="white",
                  angles="xy",scale_units="xy",scale=1,width=.003)
        ax.set(title=name,xlabel="u (µm)",aspect="equal",xlim=(-500,500),ylim=(-500,500))
    axes[0].set_ylabel("v (µm)")
    fig.colorbar(image,ax=axes,label="Projected scattering force (10⁻²⁴ N)")
    fig.suptitle(f"Selected configurations · {test}")
    save(fig,f"{test}_force")
