from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

ROOT=Path(__file__).resolve().parent
# Keep angled power fixed within each displaced-power panel. Every line is
# ordered in bare detuning and belongs to a single optical and imbalance sweep.
SECTIONS=((206,.5),(309,2.),(412,2.))


def plot_radius_lines(root=ROOT):
    rows=np.genfromtxt(root/"coarse.csv",delimiter=",",names=True)
    epsilons=np.unique(rows["imbalance"])
    fig,axes=plt.subplots(2,3,figsize=(12,6.6),sharey="row",layout="constrained")
    for i,(displaced,angled) in enumerate(SECTIONS):
        subset=rows[np.isclose(rows["displaced_mW"],displaced)&np.isclose(rows["angled_mW"],angled)]
        for j,eps in enumerate(epsilons):
            points=subset[np.isclose(subset["imbalance"],eps)]
            points=np.sort(points,order="bare_kHz")
            good=points["stable"]==1
            radius=np.where(good,points["contiguous_um"],np.nan)
            stiffness=np.where(good,points["k1"]*1e18,np.nan)
            color=plt.get_cmap("tab10")(j)
            axes[0,i].plot(points["bare_kHz"],radius,color=color,label=f"{100*eps:g}%",lw=1.5)
            axes[1,i].plot(stiffness,radius,color=color,lw=1.5)
        axes[0,i].set(title=f"{displaced} mW displaced · {angled:g} mW angled",
                      xlabel="Bare detuning (kHz)",ylim=(-5,365))
        axes[1,i].set(xlabel="Weakest stiffness (10⁻¹⁸ N/m)",ylim=(-5,365))
    axes[0,0].set_ylabel("Contiguous inward radius (µm)")
    axes[1,0].set_ylabel("Contiguous inward radius (µm)")
    handles,labels=axes[0,0].get_legend_handles_labels()
    fig.legend(handles,labels,title="Vertical imbalance",loc="outside lower center",ncol=8)
    for ext in ("png","pdf"):
        fig.savefig(root/f"stiffness_contiguous_radius.{ext}",dpi=220)
    plt.close(fig)


if __name__=="__main__":
    plot_radius_lines()
