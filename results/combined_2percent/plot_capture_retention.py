from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np

from plot_temperature import bin_temperature

root=Path(__file__).resolve().parent
powers=(206,309,412)
colors=("#245d86","#bd5928","#387c59")
fig,axes=plt.subplots(1,3,figsize=(15,4.8),layout="constrained")
axes[1].sharey(axes[0])
axes[1].tick_params(labelleft=False)
available=set()
for ax,test in zip(axes,("capture","retention")):
    for power,color in zip(powers,colors):
        path=root/f"{test}_d{power}_100_19284_series.csv"
        if not path.is_file():
            continue
        series=np.atleast_1d(np.genfromtxt(path,delimiter=",",names=True))
        if not len(series) or not np.isclose(series["time_ms"][-1],200):
            continue
        population=series["injected"]
        primary="entered" if test=="capture" else "cell_sustained"
        current="within40" if test=="capture" else "cell"
        for column,style in ((primary,"-"),(current,"--"),("escaped",":")):
            ax.plot(series["time_ms"],100*series[column]/population,style,color=color,lw=1.8)
        available.add(power)
    ax.set(xlim=(0,200),ylim=(0,102),xlabel="Time (ms)",
           title="Capture into 40 µm sphere" if test=="capture" else "Central-cell retention")
    ax.grid(axis="y",alpha=.2)
    if not ax.lines:
        ax.text(.5,.5,"Trajectory runs pending",transform=ax.transAxes,ha="center")
    primary_label="Ever entered" if test=="capture" else "Stayed continuously"
    ax.legend(handles=[Line2D([0],[0],color=".35",ls=style,label=label)
                       for style,label in (("-",primary_label),("--","Inside now"),(":","Mechanical escape"))],
              loc="best",fontsize=8,frameon=False)
temperature_ax=axes[2]
for test,color in (("capture","#387c59"),("retention","#674c83")):
    path=root/f"{test}_d412_100_19284_core_temperature.csv"
    if not path.is_file():
        continue
    data=np.genfromtxt(path,delimiter=",",names=True)
    time,temperature=bin_temperature(data["time_ms"],data["active_T_uK"])
    temperature_ax.plot(time,temperature,color=color,lw=1.45,label=test.capitalize())
temperature_ax.set(title="412 mW temperature · 1 ms bin medians",xlabel="Time (ms)",
                   ylabel="Temperature (µK)",xlim=(0,200),ylim=(0,None))
temperature_ax.grid(axis="y",alpha=.2)
if temperature_ax.lines:
    temperature_ax.legend(title="Closest half of active atoms",fontsize=8,ncol=2,frameon=False)
else:
    temperature_ax.text(.5,.5,"Temperature data pending",ha="center",transform=temperature_ax.transAxes)

if available:
    axes[0].set_ylabel("Atoms (%)")
    fig.legend(handles=[Line2D([0],[0],color=color,label=f"{power} mW displaced")
                        for power,color in zip(powers,colors) if power in available],
               ncol=3,loc="outside lower center",frameon=False)
    fig.suptitle("Combined OOT · 2% vertical cooling imbalance")
    for kind in ("png","pdf"):
        fig.savefig(root/f"capture_retention_comparison.{kind}",dpi=240)
