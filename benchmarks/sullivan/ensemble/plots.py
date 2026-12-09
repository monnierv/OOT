"""Create Fig. 4 comparisons and time-domain diagnostics from the exported CSVs."""
from pathlib import Path
import csv

import matplotlib.pyplot as plt
import numpy as np

ROOT=Path(__file__).parent
plt.rcParams.update({"font.size":11,"axes.spines.top":False,"axes.spines.right":False})

def load(name):
    table=np.genfromtxt(ROOT/(name+".csv"),delimiter=",",names=True,dtype=None,encoding="utf-8")
    return np.atleast_1d(table)

def save(fig,name):
    fig.savefig(ROOT/(name+".png"),dpi=220,bbox_inches="tight")
    plt.close(fig)

a,b=load("archive_summary"),load("main_summary")
with (ROOT/"differences.csv").open("w") as io:
    writer=csv.writer(io, lineterminator="\n")
    writer.writerow(("variant","switch_us","delta_T_mK","delta_R_um","delta_T_combined_sem","delta_R_combined_sem"))
    for row in b:
        ref=a[a["switch_key"]==row["switch_key"]][0]
        dt=row["T_K"]-ref["T_K"]
        dr=row["R_m"]-ref["R_m"]
        writer.writerow((row["variant"],row["switch_key"]/30,dt*1e3,dr*1e6,
                         dt/np.hypot(row["T_sem_K"],ref["T_sem_K"]),
                         dr/np.hypot(row["R_sem_m"],ref["R_sem_m"])))

fig,axes=plt.subplots(2,1,figsize=(8,7),sharex=True,layout="constrained")
for ax,field,sem,scale,label in zip(axes,("T_K","R_m"),("T_sem_K","R_sem_m"),
                                  (1e3,1e6),("Axial temperature (mK)","Axial cloud radius (µm)")):
    ref=a[a["switch_key"]>0]
    ax.errorbar(ref["switch_key"]/30,ref[field]*scale,ref[sem]*scale,
                fmt="o",label="Archive OOT",color="black",capsize=2)
    for variant,mark,color,label_text in (("archive_update","s","#2664a7","Julia · archived clock"),
                                          ("resolved","^","#ce651d","Julia · resolved or averaged")):
        rows=b[(b["variant"]==variant)&(b["switch_key"]>0)]
        ax.errorbar(rows["switch_key"]/30,rows[field]*scale,rows[sem]*scale,
                    fmt=mark+"-",ms=4,label=label_text,color=color,capsize=2)
    central=a[a["switch_key"]==0][0]
    ax.axhspan((central[field]-central[sem])*scale,(central[field]+central[sem])*scale,
               color="0.3",alpha=.12,label="Archive MOT ± SEM")
    mot=b[b["switch_key"]==0][0]
    ax.axhline(mot[field]*scale,color="#2664a7",linestyle=":",label="Julia MOT")
    ax.set_xscale("log")
    ax.set_ylabel(label)
axes[0].legend(ncol=2)
axes[1].set_xlabel("Quad-beam on-time (µs)")
save(fig,"fig4b_comparison")

diff=load("differences")
fig,axes=plt.subplots(2,1,figsize=(8,6),sharex=True,layout="constrained")
for ax,col,label in zip(axes,("delta_T_combined_sem","delta_R_combined_sem"),
                        ("Temperature residual (combined SEM)","Radius residual (combined SEM)")):
    for name,marker,text in (("archive_update","s","Archived clock"),("resolved","^","Resolved or averaged")):
        rows=diff[(diff["variant"]==name)&(diff["switch_us"]>0)]
        ax.plot(rows["switch_us"],rows[col],marker+"-",label=text)
    ax.axhspan(-1.96,1.96,color="0.4",alpha=.1)
    ax.axhline(0,color="0.3",lw=.8)
    ax.set_ylabel(label)
    ax.set_xscale("log")
axes[0].legend()
axes[-1].set_xlabel("Quad-beam on-time (µs)")
save(fig,"fig4b_residuals")

ref_time=load("archive_time")
sim_time=load("main_time")
fig,axes=plt.subplots(3,1,figsize=(9,8),sharex=True,layout="constrained")
for key,color,label in ((0.,"#333333","MOT"),(100.,"#2664a7","OOT · 3.33 µs"),
                        (20000.,"#ce651d","OOT · 667 µs"),(100000.,"#794b91","OOT · 3.33 ms")):
    r=ref_time[ref_time["switch_key"]==key]
    name="resolved" if key else "archive_update"
    s=sim_time[(sim_time["switch_key"]==key)&(sim_time["variant"]==name)]
    for ax,field,scale in zip(axes,("T_K","rms_z_m","survival"),(1e3,1e6,1.)):
        ax.plot(s["elapsed_s"]*1e3,s[field]*scale,color=color,label=label,lw=1.4)
        ax.plot(r["elapsed_s"]*1e3,r[field]*scale,color=color,ls=":",alpha=.65,lw=1.25)
axes[0].legend(ncol=2,title="Solid · Julia   |   Dotted · archive")
axes[0].set_ylabel("Instantaneous $T_z$ (mK)")
axes[1].set_ylabel("Instantaneous RMS $z$ (µm)")
axes[2].set_ylabel("Fraction inside 1 mm\nthroughout")
axes[2].set_xlabel("Elapsed simulation time (ms)")
axes[2].set_ylim(-.01,1.04)
save(fig,"time_evolution")

a=load("archive_obe")
fig,ax=plt.subplots(figsize=(7.5,4),layout="constrained")
t=a["elapsed_s"]
ax.plot(t[1:]*1e6,a["cumulative_force_ratio_z"][1:],label="Archived OBE")
if (ROOT/"independent_obe.csv").exists():
    o=np.loadtxt(ROOT/"independent_obe.csv",skiprows=1,delimiter=",")
    ax.plot(o[1:,0]*1e6,o[1:,1],ls="--",label="Independent OBE")
ax.axhspan(.95,1.05,color="#555555",alpha=.12)
ax.axhline(1.,color="#555555",ls=":",label="Effective-field force")
ax.axvline(.1,color="#555555",alpha=.6,ls="--")
ax.set(xscale="log",xlim=(.01,5.5),xlabel="Elapsed beam-on time (µs)",ylabel="Cumulative axial force / effective-field force")
ax.legend()
save(fig,"fig4a_force")
