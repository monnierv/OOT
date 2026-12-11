"""Plot the fixed-cooling-helicity force maps and radial diagnostics."""
from pathlib import Path
import sys

import matplotlib.pyplot as plt
import pandas as pd

here = Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/"displaced_stability"))
import plot as panels

panels.ROOT=here
panels.LABELS={"angled":"Angled only","displaced":"Displaced only","combined":"Combined"}
panels.force_maps(pd.read_csv(here/"force_maps.csv"))

data=pd.read_csv(here/"radial.csv")
fig, axes=plt.subplots(1,3,figsize=(13,4),layout="constrained",sharex=True)
for (key,label),color in zip(panels.LABELS.items(),("#2368a0","#19836f","#b75422")):
    d=data[data.geometry==key]
    axes[0].plot(d.radius_um,1e24*d.median_radial_restoring_N,color=color,label=label)
    axes[1].plot(d.radius_um,1e24*d.minimum_radial_restoring_N,color=color)
    axes[2].plot(d.radius_um,100*d.inward_fraction,color=color)
    axes[2].plot(d.radius_um,100*d.inward_and_damped_fraction,color=color,ls=":")
for i,lab in enumerate(("Median inward force (10⁻²⁴ N)","Weakest inward force (10⁻²⁴ N)",
                       "Directions inward (%)")):
    axes[i].set(xlabel="Distance from equilibrium (µm)",ylabel=lab)
    axes[i].grid(alpha=.18)
    if i<2:
        axes[i].axhline(0,color=".55",lw=.8)
axes[0].legend(frameon=False)
axes[2].set_title("Dotted: also radially damped",fontsize=10)
panels.save(fig,"radial_restoring")
