import argparse
import csv
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
import numpy as np

parser=argparse.ArgumentParser()
parser.add_argument("--root",type=Path,default=Path(__file__).resolve().parent)
parser.add_argument("--runs-only",action="store_true")
args=parser.parse_args()
ROOT=args.root
plt.rcParams.update({"font.size": 11, "axes.spines.top": False, "axes.spines.right": False})


def read(path):
    return np.genfromtxt(path, delimiter=",", names=True)


def save(fig, name):
    for ext in ("png", "pdf"):
        fig.savefig(ROOT / f"{name}.{ext}", dpi=220)
    plt.close(fig)


if not args.runs_only:
    data = read(ROOT / "stationary.csv")
    coarse = data[data["refined"] == 0]
    p = np.unique(coarse["power_mW"])
    det = np.unique(coarse["bare_kHz"])
    with (ROOT / "selected.csv").open() as f:
        selected = list(csv.DictReader(f))
    fig, axes = plt.subplots(2, 2, figsize=(10, 7), layout="constrained", sharex=True)
    for ax, column, factor, title in zip(
        axes.flat,
        ("min_stiffness_N_m", "outer_median_N", "outer_joint", "inner_joint"),
        (1e18, 1e24, 100, 100),
        ("Weakest central stiffness (10⁻¹⁸ N/m)", "Outer median inward force (10⁻²⁴ N)",
         "Outer inward and damped (%)", "Inner inward and damped (%)"),
    ):
        values = coarse[column].reshape(len(p), len(det)) * factor
        if column == "min_stiffness_N_m":
            stable = (coarse["resolved"] == 1) & (coarse["max_mode_per_s"] < 0)
            values = np.where(stable.reshape(values.shape), values, np.nan)
        image = ax.pcolormesh(det, p, values, shading="nearest", cmap="viridis")
        ax.scatter([float(r["bare_kHz"]) for r in selected], [float(r["power_mW"]) for r in selected],
                   marker="x", c="white", s=35)
        ax.set(title=title, ylabel="Angled power (mW)")
        ax.set_xlabel("Bare cooling detuning (kHz)")
        fig.colorbar(image, ax=ax)
    save(fig, "stationary_tradeoff")

    force_paths = sorted(ROOT.glob("force_p*.csv"))
    if force_paths:
        maps = [read(path) for path in force_paths]
        peak = 1e24 * max(np.hypot(m["Fu_N"], m["Fv_N"]).max() for m in maps)
        fig, axes = plt.subplots(2, 3, figsize=(11, 7.5), layout="constrained", sharex=True, sharey=True)
        for ax, path, m in zip(axes.flat, force_paths, maps):
            x, y = (np.unique(m[key]) for key in ("u_um", "v_um"))
            fu, fv = [m[k].reshape(len(y), len(x)) * 1e24 for k in ("Fu_N", "Fv_N")]
            mag = np.hypot(fu, fv)
            heat = ax.pcolormesh(x, y, np.maximum(mag, peak * 1e-4), cmap="viridis",
                                 norm=LogNorm(peak * 1e-4, peak), shading="auto", rasterized=True)
            ix = np.arange(3, len(x)-2, 7)
            iy = np.ix_(ix, ix)
            length = np.where(mag[iy] > peak * 1e-4, mag[iy], np.nan)
            ax.quiver(x[ix], y[ix], 12 * fu[iy] / length, 12 * fv[iy] / length,
                      angles="xy", scale_units="xy", scale=1, color="white", width=.003)
            row = next((r for r in selected if "p"+r["case"] == path.stem.split("_")[1]), None)
            ax.set(aspect="equal", title=(f'{row["power_mW"]} mW · {row["bare_kHz"]} kHz' if row else path.stem),
                   xlabel="u (µm)", ylabel="v (µm)")
        for ax in list(axes.flat)[len(maps):]:
            ax.set_visible(False)
        fig.colorbar(heat, ax=axes, label="Projected scattering force (10⁻²⁴ N)")
        save(fig, "selected_force_maps")

for test in ("capture", "retention", "loading"):
    paths = sorted(ROOT.glob(f"{test}_*_series.csv"))
    if not paths:
        continue
    fig, axes = plt.subplots(4, 1, figsize=(9, 9), sharex=True, layout="constrained")
    for path in paths:
        series = read(path)
        label = path.stem.removeprefix(test+"_").removesuffix("_series")
        t = series["time_ms"]
        total = np.maximum(series["injected"],1)
        metric = "cell_sustained" if test == "retention" else "entered"
        region = "cell" if test == "retention" else "within40"
        scale = 1 if test == "loading" else 100/total
        line, = axes[0].plot(t, series[metric]*scale, label=label)
        color = line.get_color()
        axes[0].plot(t, series[region]*scale, "--", color=color)
        if test == "loading":
            axes[0].plot(t, (series["within40"]-series["new_inside40"])*scale, ":", color=color)
        else:
            axes[0].plot(t, series["escaped"]*scale, ":", color=color)
        for ax, key in zip(axes[1:], ("T_uK", "centered_um", "radius_um")):
            ax.plot(t, series["active_"+key], color=color, alpha=.7)
            ax.plot(t, series[region+"_"+key], "--", color=color)
    axes[0].legend(ncol=3, fontsize=8)
    dotted="earlier arrivals still inside" if test=="loading" else "mechanical escape"
    axes[0].set_title(f"Solid: sustained or ever entered   ·   Dashed: inside now   ·   Dotted: {dotted}")
    axes[0].set_ylabel("Atoms" if test=="loading" else "Atoms (%)")
    axes[1].set_title("Solid: active cloud   ·   Dashed: atoms inside the region")
    axes[1].set_ylabel("Temperature (µK)")
    axes[2].set_ylabel("Centered RMS (µm)")
    axes[3].set_ylabel("RMS from origin (µm)")
    axes[3].set_xlabel("Elapsed time (ms)")
    save(fig, f"{test}_timeseries")

    fig, ax = plt.subplots(figsize=(8, 4), layout="constrained")
    for path in paths:
        d=read(Path(str(path).replace("_series.csv","_residence.csv")))
        d=np.atleast_1d(d)
        times=d["residence_ms"]
        if not times.size:
            continue
        # Kaplan–Meier estimate over visits. Visits from one atom are correlated.
        censored=np.genfromtxt(Path(str(path).replace("_series.csv","_residence.csv")),
                               delimiter=",",names=True,dtype=None,encoding="utf8")
        ended=np.atleast_1d(censored)["right_censored"] == False
        ended=np.asarray(ended)
        if not np.issubdtype(np.atleast_1d(censored)["right_censored"].dtype,np.bool_):
            ended=np.atleast_1d(censored)["right_censored"] == "false"
        unique=np.unique(times[ended])
        at_risk=np.array([(times>=t).sum() for t in unique])
        event=np.array([(ended & (times==t)).sum() for t in unique])
        surv=np.cumprod(1-event/at_risk) if unique.size else np.array([])
        ax.step(np.r_[0,unique],np.r_[1,surv],where="post",label=path.stem.removesuffix("_series"))
    ax.set(xlabel="Time inside 40 µm sphere (ms)",ylabel="Fraction of visits still inside",ylim=(0,1.03))
    if ax.lines:
        ax.legend(fontsize=8)
    save(fig,f"{test}_residence")

    fig, axes=plt.subplots(1, min(5,len(paths)),figsize=(max(4,3*min(5,len(paths))),3.5),
                           layout="constrained",squeeze=False)
    for ax,path in zip(axes.flat,paths):
        d=np.atleast_1d(read(Path(str(path).replace("_series.csv","_paths.csv"))))
        for i in np.unique(d["atom"]):
            a=d[d["atom"]==i]
            ax.plot(a["u_um"],a["v_um"],lw=.7)
            ax.scatter(a["u_um"][0],a["v_um"][0],s=9)
        ax.add_patch(plt.Circle((0,0),40,fill=False,ls=":",color="black"))
        ax.set(title=path.stem.removesuffix("_series"),xlabel="u (µm)",ylabel="v (µm)",
               xlim=(-350,350),ylim=(-350,350),aspect="equal")
    save(fig,f"{test}_trajectories")

for test in ("capture", "retention", "loading"):
    paths=sorted(ROOT.glob(f"{test}_*_series.csv"))
    if not paths:
        continue
    fig, axes = plt.subplots(2, 2, figsize=(10, 6.5), sharex=True, layout="constrained")
    for ax,radius in zip(axes.flat,(10,20,30,40)):
        for path in paths:
            data=read(path)
            label=path.stem.removeprefix(test+"_").removesuffix("_series")
            norm=1 if test=="loading" else 100/np.maximum(data["injected"],1)
            ax.plot(data["time_ms"],data[f"within{radius}"]*norm,label=label)
        ax.set(title=f"Within {radius} µm",ylabel="Atoms" if test=="loading" else "Atoms (%)",
               xlabel="Elapsed time (ms)")
    axes[0,0].legend(fontsize=8)
    save(fig,f"{test}_central_occupation")
