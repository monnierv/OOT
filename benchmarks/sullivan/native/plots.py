"""Compare the native OOT sweep with the published numerical reference."""
from pathlib import Path
import csv

import matplotlib.pyplot as plt
import numpy as np

DIR = Path(__file__).parent
OLD = DIR.parent / "ensemble"
def read(path):
    return np.atleast_1d(np.genfromtxt(path, delimiter=",", names=True, encoding="utf8"))

data = [(f,read(f)[0]) for f in DIR.glob("tau_*_summary.csv")]
long_runs = {}
for f,r in data:
    if not np.isclose(r["duration_s"],.01) or int(r["seed"]) != 17404 or "_no_aux" in f.stem:
        continue
    key = round(float(r["tau_s"])*3e7, 5)
    previous=long_runs.get(key)
    if previous is None or r["atoms"]>previous[1]["atoms"]:
        long_runs[key]=(f,r)
# In the cycle-average limit the generator is independent of the period.
# Reuse the same matched-seed trajectory for either short time if missing.
for key,other in ((.1,1.),(1.,.1)):
    if key not in long_runs and other in long_runs and long_runs[other][1]["average"]==1:
        f,r=long_runs[other]
        repeated=r.copy()
        repeated["tau_s"]=key/3e7
        long_runs[key]=(f,repeated)
main=sorted(long_runs.values(), key=lambda item:item[1]["tau_s"])
archive = read(OLD/"archive_summary.csv")
plt.rcParams.update({"font.size":11,"axes.spines.top":False,"axes.spines.right":False})
with (DIR/"comparison.csv").open("w") as file:
    writer=csv.writer(file, lineterminator="\n")
    writer.writerow(("tau_us","atoms","switching_model","native_T_mK","native_T_sem_mK","native_R_um","native_R_sem_um",
                     "archive_T_mK","archive_R_um","delta_T_mK","delta_R_um","native_survival",
                     "excited_fraction","absorption_Hz","stimulated_Hz","spontaneous_Hz","auxiliary_Hz"))
    for _,row in main:
        q=archive[np.argmin(abs(archive["switch_key"]/3e7-row["tau_s"]))]
        tt,rr=row["T_K"]*1e3,row["R_m"]*1e6
        at,ar=q["T_K"]*1e3,q["R_m"]*1e6
        writer.writerow((row["tau_s"]*1e6,int(row["atoms"]),"averaged_generator" if row["average"] else "resolved",tt,row["T_sem_K"]*1e3,rr,row["R_sem_m"]*1e6,
                         at,ar,tt-at,rr-ar,row["survival"],row["excited_fraction"],
                         row["absorption_Hz"],row["stimulated_Hz"],row["spontaneous_Hz"],row["auxiliary_Hz"]))

def plot_centered_sweep():
    """Average the instantaneous centered width over each full run."""
    archive_centered = read(OLD / "archive_centered_time.csv")
    native = {}
    for path, summary in data:
        if not np.isclose(summary["duration_s"], .01) or "_no_aux" in path.stem:
            continue
        trace = read(path.with_name(path.name.replace("_summary", "")))
        if "centered_rms_z_m" not in trace.dtype.names:
            continue
        key = round(float(summary["tau_s"]) * 3e7, 5)
        previous = native.get(key)
        if previous is None or int(summary["atoms"]) > int(previous[0]["atoms"]):
            native[key] = (summary, float(trace["centered_rms_z_m"].mean()))
    for key, counterpart in ((.1, 1.), (1., .1)):
        if key not in native and counterpart in native and native[counterpart][0]["average"]:
            native[key] = native[counterpart]
    keys = np.sort(archive["switch_key"])
    missing = set(keys) - native.keys()
    if missing:
        raise ValueError(f"Missing centered native traces for switching keys {sorted(missing)}")
    rows = []
    for key in keys:
        a = archive[archive["switch_key"] == key][0]
        n, width = native[key]
        r = archive_centered[archive_centered["switch_key"] == key]
        rows.append((key / 30, int(n["atoms"]), int(n["average"]), 1e3*n["T_K"],
                     1e3*n["T_sem_K"], 1e6*width, 1e3*a["T_K"], 1e3*a["T_sem_K"],
                     1e6*r["centered_rms_z_m"].mean()))
    with (DIR / "comparison_centered.csv").open("w") as file:
        writer = csv.writer(file, lineterminator="\n")
        writer.writerow(("tau_us", "atoms", "averaged_generator", "native_T_mK",
                         "native_T_sem_mK", "native_centered_width_um", "archive_T_mK",
                         "archive_T_sem_mK", "archive_centered_width_um"))
        writer.writerows(rows)

    values = np.asarray(rows)
    t, atoms, averaged, t_native, t_native_sem, w_native, t_archive, t_archive_sem, w_archive = values.T
    switch = t > 0
    resolved = switch & (averaged == 0)
    rapid = switch & (averaged == 1)
    fig, axes = plt.subplots(2, 1, figsize=(8, 7), sharex=True, layout="constrained")
    for ax, n, a, ne, ae, label in (
        (axes[0], t_native, t_archive, t_native_sem, t_archive_sem, "Axial temperature (mK)"),
        (axes[1], w_native, w_archive, None, None, "Centered axial RMS width (µm)"),
    ):
        ax.errorbar(t[switch], a[switch], None if ae is None else ae[switch],
                    fmt="o", color="0.25", capsize=2, label="Sullivan OOT archive")
        ax.errorbar(t[resolved], n[resolved], None if ne is None else ne[resolved],
                    fmt="s-", color="#2878ae", capsize=2, label="Native OOT")
        ax.errorbar(t[rapid], n[rapid], None if ne is None else ne[rapid],
                    fmt="^", color="#8d4f9e", capsize=2, label="Native OOT · averaged generator")
        ax.axhline(n[0], color="#2878ae", linestyle=":", label="Native MOT")
        ax.axhline(a[0], color="0.25", linestyle="--", label="Sullivan MOT archive")
        ax.set(xscale="log", ylabel=label)
        for i in np.flatnonzero(switch & (atoms < 100)):
            ax.annotate(str(int(atoms[i])), (t[i], n[i]), xytext=(0, 8),
                        textcoords="offset points", ha="center", fontsize=7, color="0.25")
    axes[0].legend(ncol=2)
    axes[-1].set_xlabel("Quad-beam on-time (µs) · labels show sample sizes below 100")
    fig.savefig(DIR / "fig4b_native.png", dpi=220, bbox_inches="tight")
    plt.close(fig)


plot_centered_sweep()

fig,axes=plt.subplots(3,1,figsize=(8,8),sharex=True,layout="constrained")
for target in (0,33.333e-6,666.667e-6,.00333333):
    row=next(((p,r) for p,r in main if np.isclose(r["tau_s"],target,rtol=1e-4,atol=1e-13)),None)
    if row is None:
        continue
    f,s=row
    tr=read(f.with_name(f.name.replace("_summary","")))
    name="MOT" if target==0 else f"OOT · {1e6*s['tau_s']:.3g} µs"
    name+=f" ({int(s['atoms'])} atoms)"
    for ax,field,scale in zip(axes,("T_K","rms_z_m","survival"),(1e3,1e6,1.)):
        ax.plot(tr["time_s"]*1e3,tr[field]*scale,label=name,linewidth=1)
for ax,label in zip(axes,("Instantaneous axial T (mK)","Instantaneous RMS z (µm)","Sustained containment")):
    ax.set_ylabel(label)
axes[0].legend(ncol=2)
axes[-1].set_xlabel("Elapsed time (ms)")
axes[-1].set_ylim(-.01,1.04)
fig.savefig(DIR/"native_time.png",dpi=220,bbox_inches="tight")

if (DIR/"displacement.csv").exists():
    force=read(DIR/"displacement.csv")
    fig,axes=plt.subplots(2,1,figsize=(8,7),layout="constrained")
    ax=axes[0]
    x=force["z_m"]*1e6
    for field,label,color,ls in (("total_N","Total","#2878ae","-"),
                                 ("cooling_N","Cooling scattering","0.28","--"),
                                 ("auxiliary_N","Auxiliary recoil","#ce651d","-."),
                                 ("conservative_N","Conservative","#794b91",":")):
        ax.plot(x,force[field]*1e22,label=label,color=color,ls=ls)
    ax.axhline(0,lw=.7,color="0.4")
    ax.set(xlabel="Axial position (µm)",ylabel="Axial force ($10^{-22}$ N)")
    ax.legend(ncol=2)
    ax=axes[1]
    for f in sorted(DIR.glob("tau_*_n100_*seed17405*.csv")):
        if f.name.endswith("_summary.csv"):
            continue
        result=read(f)
        if "mean_z_m" not in result.dtype.names:
            continue
        auxiliary="_no_aux" not in f.stem
        color="#ce651d" if auxiliary else "#2878ae"
        tag="Auxiliary scattering on" if auxiliary else "Auxiliary scattering off"
        ax.plot(result["time_s"]*1e3,result["mean_z_m"]*1e6,color=color,label=tag+" · centroid")
        ax.plot(result["time_s"]*1e3,result["centered_rms_z_m"]*1e6,color=color,ls=":",
                label=tag+" · centered RMS")
    ax.set(xlabel="Time (ms)",ylabel="Axial centroid and width (µm)")
    if ax.lines:
        ax.legend(fontsize=9,ncol=2,loc="upper center",bbox_to_anchor=(.5,-.20))
    fig.savefig(DIR/"auxiliary_displacement.png",dpi=220,bbox_inches="tight")
    plt.close(fig)


def plot_centered_10ms():
    """Use matched 33.3 µs runs and the instantaneous cloud centroid."""
    archive_centered = read(OLD / "archive_centered_time.csv")
    archive_trace = read(OLD / "archive_time.csv")
    key = 1000
    archive_trace = archive_trace[archive_trace["switch_key"] == key]
    archive_centered = archive_centered[archive_centered["switch_key"] == key]
    assert np.allclose(archive_trace["elapsed_s"], archive_centered["elapsed_s"])
    stem = "tau_3.33333333e-05_n100_t0.01_h1e-05_seed17405_w0.01_P2_resolved"
    native = read(DIR / (stem + ".csv"))
    control = read(DIR / (stem + "_no_aux.csv"))
    fig, axes = plt.subplots(3, 1, figsize=(8, 8), sharex=True, layout="constrained")
    fig.suptitle("Sullivan OOT · 33.3 µs per quad")
    fields = ("T_K", "centered_rms_z_m", "mean_z_m")
    scales = (1e3, 1e6, 1e6)
    labels = ("Axial temperature (mK)", "Centered axial RMS width (µm)", "Axial centroid (µm)")
    for ax, field, scale, label in zip(axes, fields, scales, labels):
        ref = archive_trace if field == "T_K" else archive_centered
        ax.plot(ref["elapsed_s"]*1e3, ref[field]*scale, "--", color="0.25",
                lw=1, label="Sullivan archive")
        ax.plot(native["time_s"]*1e3, native[field]*scale, color="#b7541a",
                lw=1, label="native OOT")
        ax.plot(control["time_s"]*1e3, control[field]*scale, color="#2878ae",
                lw=1, label="native control")
        ax.set_ylabel(label)
    axes[0].legend(ncol=3, fontsize=8, frameon=False)
    axes[-1].set(xlabel="Elapsed time (ms)", xlim=(0, 10))
    fig.savefig(DIR / "fig4b_centered_10ms.png", dpi=220, bbox_inches="tight")
    plt.close(fig)


plot_centered_10ms()
