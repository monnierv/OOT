"""Analyze saved trajectories and render the presentation figures."""
from pathlib import Path
from itertools import product
import json
import tomllib

import matplotlib.pyplot as plt
import numpy as np
from scipy.spatial import ConvexHull
from scipy.stats import binomtest, chi2

ROOT = Path(__file__).parent
def toml(name):
    return tomllib.loads((ROOT / name).read_text())
def read(path):
    return np.genfromtxt(path, delimiter=",", names=True)
def save(fig, name):
    for extension in ("png", "pdf"):
        options = {"dpi": 260} if extension == "png" else {}
        fig.savefig(ROOT / f"{name}.{extension}", **options)
    plt.close(fig)

plt.rcParams.update({"font.size": 13, "axes.spines.top": False, "axes.spines.right": False,
                     "pdf.fonttype": 42, "axes.grid": True, "grid.alpha": .16})
BLUE, ORANGE, GREEN, PURPLE = "#2368a0", "#b75422", "#19836f", "#805893"
AXIS_COLORS = (BLUE, ORANGE, GREEN)
c, d = toml("configuration.toml"), toml("center.toml")
events = np.concatenate([read(ROOT / f"batch_{i}_events.csv") for i in range(1, 11)])
assert np.array_equal(events["atom"], np.arange(1, 101))
n = len(events)
dt = c["time_step_s"]
end = c["steps"] * dt
sample_dt = dt * c["record_every_steps"]
time = np.arange(c["steps"] // c["record_every_steps"] + 1) * sample_dt
t = time * 1000
positions = np.full((n, len(t), 3), np.nan)
velocity = np.full_like(positions, np.nan)
state = np.full((n, len(t)), -1)
stop = np.zeros(n)
terminal_positions = np.zeros((n, 3))
trace_files = [ROOT / f"batch_{i}_trajectory.csv" for i in range(1, 11)]
for path in trace_files:
    raw = read(path)
    for identifier in np.unique(raw["atom"]).astype(int):
        i = identifier - 1
        rows = raw[raw["atom"] == identifier]
        stop[i] = rows["t_s"][-1]
        terminal_positions[i] = [rows[a + "_m"][-1] for a in "xyz"]
        k = np.rint(rows["t_s"] / sample_dt).astype(int)
        keep = np.isclose(rows["t_s"], k * sample_dt, atol=1e-10, rtol=0)
        positions[i, k[keep]] = np.column_stack([rows[a + "_m"][keep] for a in "xyz"])
        velocity[i, k[keep]] = np.column_stack([rows["v" + a + "_m_s"][keep] for a in "xyz"])
        state[i, k[keep]] = rows["state"][keep]
assert np.isfinite(positions[:, 0]).all()
assert np.allclose(stop, np.where((events["escaped"]+events["lost"])>0, stop, end), atol=1e-10)
escape = (events["escaped"][:, None] == 1) & (time[None, :] >= stop[:, None]-1e-11)
lost = (events["lost"][:, None] == 1) & (time[None, :] >= events["loss_time_s"][:, None]-1e-11)
active = ~(escape | lost)
assert np.isfinite(positions[active]).all()
grating = np.array([a["grating"] for a in c["auxiliary_pairs"]])
basis = np.asarray(d["principal_axis_vectors_rows"])
half = c["central_cell_half_width_m"]
central = active & (np.max(np.abs(positions @ grating.T), axis=2) <= half)
sustained = active & (time[None, :] < events["first_exit_s"][:, None] - 1e-11)
assert np.all(central[:, 0]) and np.all(sustained <= central)
# Sustained survival ends at first central-well exit or permanent loss.
failure_time = np.minimum(events["first_exit_s"], events["loss_time_s"])
failed = failure_time <= end
exposure = np.minimum(failure_time, end).sum()
failures = int(failed.sum())
lifetime = exposure / failures
rate_limits = chi2.ppf([.025, .975], [2 * failures, 2 * (failures + 1)]) / (2 * exposure)
lifetime_interval = (1 / rate_limits[::-1]).tolist()
p = positions @ basis
v = velocity @ basis
scale = c["mass_kg"] / 1.380649e-23 * 1e6

def metrics(mask):
    x = np.where(mask[..., None], p, np.nan)
    u = np.where(mask[..., None], v, np.nan)
    centroid = np.nanmean(x, axis=0)
    widths = np.nanstd(x, axis=0, ddof=0) * 1e6
    temp = np.nanvar(u, axis=0, ddof=0) * scale
    rms = np.linalg.norm(widths, axis=1)
    origin = np.sqrt(np.nansum(np.nanmean(x*x, axis=0), axis=1)) * 1e6
    return temp, widths, rms, centroid * 1e6, origin

T, W, R, centroid, origin = metrics(central)
Ta, Wa, Ra, centroid_a, origin_a = metrics(active)
Tm, Tma = T.mean(axis=1), Ta.mean(axis=1)
C = np.linalg.norm(centroid, axis=1)
percent = np.array([sustained.mean(0), central.mean(0), escape.mean(0), lost.mean(0)]) * 100

# Compare non-overlapping 25 ms blocks to the late 50 ms reference. Pick
# the earliest suffix whose blocks stay within 20% of late width and T.
blocks = []
for a in range(0, 250, 25):
    use = (t > a) & (t <= a+25+1e-9)
    blocks.append([a, a+25, float(Tm[use].mean()), float(R[use].mean()), float(percent[0,use][-1])])
blocks = np.array(blocks)
reference = blocks[-2:, 2:4].mean(0)
stable = np.all(np.abs(blocks[:,2:4] / reference - 1) <= .2, axis=1)
start = next((int(blocks[i,0]) for i in range(1, len(blocks)-1) if np.all(stable[i:])), None)
steady = start is not None
start = start if steady else 200
use = (t > start) & (t <= 250+1e-9)

def aggregate(xs):
    temp, widths, radius, cm, radial = xs
    return np.r_[temp.mean(axis=1).mean(), temp.mean(axis=0), widths.mean(axis=0),
                 radius.mean(), np.linalg.norm(cm, axis=1).mean(), radial.mean()]

steady_c = aggregate((T[use], W[use], R[use], centroid[use], origin[use]))
steady_a = aggregate((Ta[use], Wa[use], Ra[use], centroid_a[use], origin_a[use]))
rng = np.random.default_rng(7038)
draws = rng.integers(0, n, (400, n))
def bootstrap(mask, estimate):
    # Resample complete atom histories so averaging does not treat times as independent.
    pm, vm = p[:, use], v[:, use]
    mk = mask[:, use]
    out = []
    for idx in draws:
        x = np.where(mk[idx, :, None], pm[idx], np.nan)
        u = np.where(mk[idx, :, None], vm[idx], np.nan)
        tw = np.nanvar(u, axis=0) * scale
        ww = np.nanstd(x, axis=0) * 1e6
        out.append(aggregate((tw, ww, np.linalg.norm(ww, axis=1),
                     np.nanmean(x, axis=0)*1e6,
                     np.sqrt(np.nansum(np.nanmean(x*x, axis=0), axis=1))*1e6)))
    delta = 1.96 * np.std(out, axis=0, ddof=1)
    return [np.maximum(0, estimate-delta).tolist(), (estimate+delta).tolist()]

def fraction(mask, i):
    k = int(mask[:,i].sum())
    ci = binomtest(k,n).proportion_ci()
    return [k, ci.low, ci.high]

def event_rates(cohort):
    rates = {}
    counts_mask = np.asarray(cohort)
    exposure = events["active_steps"]*dt*counts_mask
    for col in ("absorption", "spontaneous", "stimulated", "auxiliary"):
        counts = events[col]*counts_mask
        samples = counts[draws].sum(axis=1) / exposure[draws].sum(axis=1)
        rates[col] = [float(counts.sum()/exposure.sum()), *np.percentile(samples,[2.5,97.5])]
    return rates

rates = event_rates(np.ones(n, dtype=bool))
retained_rates = event_rates(sustained[:,-1])

summary = dict(steady_start_ms=start, stationary_suffix=steady, steady_end_ms=250,
    batches=len(trace_files), atoms=n,
    exponential_survival_fit=dict(lifetime_s=lifetime, lifetime_95ci_s=lifetime_interval,
                                  rate_per_s=1/lifetime, observed_exits=failures, exposure_atom_s=exposure),
    realized_initial_temperature_uK=Tm[0], initial_rms_radius_um=origin[0],
    initial_max_radius_um=float(np.linalg.norm(positions[:,0],axis=1).max()*1e6),
    initial_mean_velocity_m_s=np.mean(velocity[:,0],axis=0).tolist(),
    survival={str(x):fraction(sustained,int(round(x/(sample_dt*1000)))) for x in (1,10,100,250)},
    endpoint=fraction(central,-1), escape=fraction(escape,-1), loss=fraction(lost,-1),
    rates_Hz=rates, sustained_rates_Hz=retained_rates, shelving_events=int(events["shelved"].sum()),
    repumping_events=int(events["repumped"].sum()),
    shelved_at_end=int(np.sum(active[:,-1] & (state[:,-1]==7))),
    steady_metrics_keys=["T_mean_uK","T1_uK","T2_uK","T3_uK","width1_um","width2_um",
                         "width3_um","centered_radius_um","centroid_um","origin_radius_um"],
    central_steady=steady_c.tolist(), active_steady=steady_a.tolist(),
    central_95ci=bootstrap(central, steady_c), active_95ci=bootstrap(active, steady_a),
    blocks=blocks.tolist())
(ROOT/"summary.json").write_text(json.dumps(summary,indent=2)+"\n")
np.savetxt(ROOT/"time_series.csv", np.column_stack((t,percent.T,T,Tm,Ta,Tma,W,R,origin,centroid,C,Wa,Ra,origin_a,centroid_a,
         np.sum(active & (state==7), axis=0))), delimiter=",",comments="",
    header="time_ms,sustained_pct,central_pct,mechanical_escape_pct,electronic_loss_pct,T1_central_uK,T2_central_uK,T3_central_uK,Tmean_central_uK,T1_active_uK,T2_active_uK,T3_active_uK,Tmean_active_uK,width1_central_um,width2_central_um,width3_central_um,centered_radius_central_um,origin_radius_central_um,centroid1_central_um,centroid2_central_um,centroid3_central_um,centroid_magnitude_central_um,width1_active_um,width2_active_um,width3_active_um,centered_radius_active_um,origin_radius_active_um,centroid1_active_um,centroid2_active_um,centroid3_active_um,metastable_atoms")

def style(ax, label):
    ax.set(xlabel="Elapsed time (ms)", ylabel=label, xlim=(0,250))

def retention(ax, detailed=True):
    for y, color, label, ls in zip(percent, (BLUE, GREEN, ORANGE, PURPLE),
        ("Sustained central", "In central well", "Mechanical escape", "Electronic loss"), ("-","--","-","--")):
        ax.step(t,y,where="post",color=color,ls=ls,lw=2,label=label)
    if not detailed:
        ax.plot(t, 100*np.exp(-time/lifetime), color="0.25", ls=":", lw=1.9,
                label=f"Exponential fit · τ = {lifetime*1000:.0f} ms")
    ax.set(ylim=(-3,103))
    ax.legend(ncol=2,fontsize=10,loc="center left",frameon=False)

def compact_trace(y, detailed):
    if detailed:
        return y
    window = np.ones(11)
    return np.convolve(y, window, mode="same") / np.convolve(np.ones_like(y), window, mode="same")

def temperature(ax, detailed=True):
    if detailed:
        for i,color in enumerate(AXIS_COLORS):
            ax.plot(t,T[:,i],color=color,lw=1,alpha=.68,label=f"Central · axis {i+1}")
        ax.plot(t,Tm,color="#23364b",lw=2,label="Central · 3D mean")
    else:
        ax.plot(t,compact_trace(Tma,False),color=ORANGE,lw=1.8,label="All active · 3D mean")
    ax.legend(ncol=2,fontsize=10,frameon=False)

def radius(ax,detailed=True):
    if detailed:
        for i,color in enumerate(AXIS_COLORS):
            ax.plot(t,W[:,i],color=color,lw=1,alpha=.68,label=f"Central · axis {i+1}")
    ax.plot(t,compact_trace(R,detailed),color="#23364b",lw=2,label="Central · centered 3D")
    ax.plot(t,compact_trace(C,detailed),color=GREEN,ls="--",lw=1.3,label="Central · centroid displacement")
    if detailed:
        ax.plot(t,Ra,color=PURPLE,ls=":",lw=1.3,label="All active · centered 3D")
    ax.legend(ncol=2,fontsize=10,frameon=False)

panels=((retention,"Atom retention (%)","retention"),
        (temperature,"Temperature (µK)","temperature"),
        (radius,"RMS confinement radius (µm)","confinement"))
for fn,label,name in panels:
    if name == "temperature":
        fig,(ax,all_ax)=plt.subplots(2,1,figsize=(9,7),sharex=True,layout="constrained")
        temperature(ax)
        ax.set_title("Atoms in the central well")
        for i,color in enumerate(AXIS_COLORS):
            all_ax.plot(t,Ta[:,i],color=color,lw=1,alpha=.68,label=f"Axis {i+1}")
        all_ax.plot(t,Tma,color="#23364b",lw=2,label="3D mean")
        all_ax.set_title("Entire active ensemble")
        all_ax.legend(ncol=4,fontsize=10,frameon=False)
        style(all_ax,label)
        ax.set(ylabel=label,xlim=(0,250))
    else:
        fig,ax=plt.subplots(figsize=(9,4.4),layout="constrained")
        fn(ax)
        style(ax,label)
    save(fig,name)
fig,axes=plt.subplots(3,1,figsize=(9,9.1),sharex=True,layout="constrained")
for ax,(fn,label,_) in zip(axes,panels):
    fn(ax,False)
    ax.set(ylabel=label,xlim=(0,250))
axes[-1].set_xlabel("Elapsed time (ms)")
save(fig,"results_without_technical_noise")

# Project the central cell's corners onto each principal plane. A projection
# of an atom inside its outline still needs the third coordinate for membership.
corners=np.array(list(product((-half,half),repeat=3))) @ grating @ basis * 1e6
fig,axes=plt.subplots(1,3,figsize=(13,4.4),layout="constrained")
for ax,(i,j) in zip(axes,((0,1),(0,2),(1,2))):
    xy=corners[:,[i,j]]
    h=ConvexHull(xy).vertices
    ax.plot(*xy[np.r_[h,h[0]]].T,ls="--",lw=1,color="0.45",label="Projected central cell")
    ax.scatter(p[:,0,i]*1e6,p[:,0,j]*1e6,s=18,facecolors="none",edgecolors=ORANGE,label="Initial")
    end_c=central[:,-1]
    ax.scatter(p[end_c,-1,i]*1e6,p[end_c,-1,j]*1e6,s=12,color=BLUE,alpha=.62,label="Final · central")
    outside=active[:,-1] & ~end_c
    ax.scatter(p[outside,-1,i]*1e6,p[outside,-1,j]*1e6,s=25,marker="x",color=PURPLE,label="Final · outside")
    terminal = ~active[:,-1]
    ends = terminal_positions @ basis * 1e6
    ax.scatter(ends[terminal,i],ends[terminal,j],
               s=22,marker="+",color="#8d341f",label="Last recorded · escaped/lost")
    ax.set(xlabel=f"Principal axis {i+1} (µm)",ylabel=f"Principal axis {j+1} (µm)",aspect="equal")
handles, labels = axes[0].get_legend_handles_labels()
fig.legend(handles,labels,ncol=3,fontsize=9,loc="outside lower center",frameon=False)
save(fig,"spatial_distribution")

# A fixed evenly spaced atom-ID sample preserves failures without selecting
# for successful confinement. Both failed and retained examples are annotated.
chosen=np.arange(0,n,10)
fig,axes=plt.subplots(3,1,figsize=(9,7),sharex=True,layout="constrained")
status=[f"{i+1}:" + (" central" if sustained[i,-1] else " left central") for i in chosen]
for j,ax in enumerate(axes):
    for i in chosen:
        ax.plot(t,p[i,:,j]*1e6,lw=.9,alpha=.8,label=f"Atom {i+1}")
    ax.set(ylabel=f"Axis {j+1} (µm)",xlim=(0,250))
axes[0].legend(ncol=5,fontsize=8,frameon=False)
axes[-1].set_xlabel("Elapsed time (ms)")
fig.suptitle("Fixed atom-ID sample")
save(fig,"trajectories")
(ROOT/"trajectory_sample.txt").write_text("\n".join(status)+"\n")

def write_report():
    s = summary
    def counted(item):
        k,lo,hi = item
        return f"{k}/100 ({100*lo:.1f}–{100*hi:.1f}% CI)"
    def cell(values, interval, i):
        return f"{values[i]:.3g} [{interval[0][i]:.3g}, {interval[1][i]:.3g}]"
    stable_text = ("The first qualifying suffix met this criterion."
                   if steady else "No suffix of two or more blocks met this criterion. The last 50 ms are reported as a late-time window.")
    lines = [
        "# Transverse OOT without technical noise", "",
        "## Configuration and loading", "",
        "The run used 100 atoms for 250 ms. The configured 10 µK Maxwell–Boltzmann distribution has independent mean-zero velocity components. "
        "Positions were drawn uniformly by volume inside a 30 µm-radius sphere about the intended site. Initial internal states were drawn from the ground manifold by the simulation. "
        "These distributions represent the prepared molasses sample. Time zero is OOT activation with cooling beams already on. The run has no separate molasses-preparation trajectory.", "",
        f"The realized launch was {s['realized_initial_temperature_uK']:.2f} µK, with {s['initial_rms_radius_um']:.2f} µm RMS radius "
        f"and {s['initial_max_radius_um']:.2f} µm maximum radius. The nominal rms speed per axis was "
        f"{np.sqrt(1.380649e-23*c['initial_temperature_K']/c['mass_kg'])*100:.2f} cm/s.", "",
        "The live optical defaults are 1479.734 nm nominal auxiliary wavelength, 51.5 mW total auxiliary power, 200 µm auxiliary waist, "
        "10 mrad crossing half-angle, 0.75 cooling saturation per beam, 5 mm cooling waist, and −840 kHz bare cooling detuning. "
        "The mechanical step was 10 µs and the trajectories were recorded every 0.1 ms. No technical-noise schedule, static misalignment, or background magnetic field was applied. "
        "Gravity was off, as in the transverse default.", "",
        "Run-specific inputs are 100 atoms and the 30 µm load radius. Auxiliary photon scattering and metastable repumping were explicitly enabled as requested. Both are off in the stock initializer. "
        "The default repumper is a 496.83 nm, 1 mW, 1 mm-waist linear beam at zero bare detuning. Cooling photon events and recoil, local state pumping, full Stark interactions, and the occupied-state force were active. "
        "The parameter audit compares the live transverse initializer to the actual configuration. See [configuration.toml](configuration.toml).", "",
        "## Trap center", "",
        f"The effective detuning is **{d['center_detuning_Hz']/1000:.2f} kHz** at rest, weighted by the resolved absorption strengths and stationary ground occupations. "
        f"The dressed line range is {d['center_detuning_min_Hz']/1000:.2f} to {d['center_detuning_max_Hz']/1000:.2f} kHz.", "",
        "Excited-manifold fictitious-field gradient in the Cartesian cooling frame, in T/m. Rows are field components and columns are spatial derivatives.", "", "```text"]
    lines.extend("  ".join(f"{x:+.7g}" for x in row) for row in d["gradient_T_per_m_rows"])
    lines.extend(["```", "",
        "Gradient eigenvalues in T/m are "+", ".join(f"{x:+.7g}" for x in d["gradient_eigenvalues_T_per_m"])+".", "",
        "| Principal axis | Restoring stiffness (N/m) | Projected velocity damping (kg/s) |",
        "|---|---:|---:|"])
    for i,(k,b) in enumerate(zip(d["principal_stiffness_N_per_m"],d["principal_axis_damping_kg_per_s"]),1):
        lines.append(f"| {i} | {k:.5g} | {b:.5g} |")
    lines.extend(["", "Axes are eigenvectors of the symmetric restoring matrix, ordered by increasing stiffness. The shared stationary-force diagnostic includes cooling and the state-dependent Stark force. "
        "Auxiliary recoil and temporary shelving enter trajectory evolution. The complete matrices and axis vectors are in [center.toml](center.toml).", "",
        "## Retention and events", "",
        "| Outcome | Count and 95% binomial CI |","|---|---:|"])
    lines.extend(f"| Sustained central at {x} ms | {counted(y)} |" for x,y in s["survival"].items())
    lines.extend(f"| {label} at 250 ms | {counted(s[key])} |" for label,key in
                 (("Central occupation","endpoint"),("Mechanical escape","escape"),("Permanent electronic loss","loss")))
    lines.extend(["",
        f"The 250 ms slide includes a constant-hazard fit to sustained central retention, "
        f"S(t) = exp(−t/τ), with τ = {1e3*lifetime:.0f} ms "
        f"(95% count-based interval {1e3*lifetime_interval[0]:.0f}–{1e3*lifetime_interval[1]:.0f} ms). "
        f"The likelihood uses {failures} first failures and {exposure:.3f} atom·s at risk. "
        "Atoms remaining in the central well at 250 ms are right-censored.", "",
        f"Observed {s['shelving_events']} shelving events and {s['repumping_events']} returns to the cooling cycle after shelving. "
        f"At the final sample, {s['shelved_at_end']} active atoms were in the metastable manifold. "
        "The default repumper uses the two modeled return branches and zero unmodeled permanent branching.", "",
        "| Event rate per active atom (s⁻¹) | All active exposure | Sustained-central cohort |","|---|---:|---:|"])
    for key in ("absorption","spontaneous","stimulated","auxiliary"):
        a=s["rates_Hz"][key]; b=s["sustained_rates_Hz"][key]
        name={"absorption":"Cooling absorption","spontaneous":"Cooling spontaneous scattering","stimulated":"Cooling stimulated emission","auxiliary":"Auxiliary scattering"}[key]
        lines.append(f"| {name} | {a[0]:.3g} [{a[1]:.3g}, {a[2]:.3g}] | {b[0]:.3g} [{b[1]:.3g}, {b[2]:.3g}] |")
    lines.extend(["", "Rates divide counts accumulated across the full run by atom-time before mechanical escape or permanent loss, with atom-level bootstrap intervals. "
         "The sustained-central column selects trajectories that remained inside the central well throughout 250 ms.", "",
        "## Temperature and confinement", "",
        f"Averaging interval is **{start}–250 ms**. The selection compares each 25 ms block against the final 50 ms mean in both central temperature and centered radius using a 20% tolerance. {stable_text} "
        "The tested block means are saved in [summary.json](summary.json).", "",
        "| Observable | Central population | Entire active ensemble |","|---|---:|---:|"])
    for i,name in enumerate(("Mean 3D temperature (µK)","Axis 1 temperature (µK)","Axis 2 temperature (µK)","Axis 3 temperature (µK)",
        "Axis 1 centered width (µm)","Axis 2 centered width (µm)","Axis 3 centered width (µm)",
        "Centered 3D RMS radius (µm)","Centroid displacement (µm)","Origin-referenced 3D RMS radius (µm)")):
        lines.append(f"| {name} | {cell(s['central_steady'],s['central_95ci'],i)} | {cell(s['active_steady'],s['active_95ci'],i)} |")
    lines.extend(["", "Thermal and spatial intervals are point estimates ±1.96 bootstrap standard errors, bounded at zero. Resampling entire trajectories preserves temporal correlations. Temperatures use the population velocity variance after subtracting the instantaneous mean. "
        "The 3D temperature is the mean of the three component temperatures. Central statistics use all atoms currently in the central cell, including returns. "
        "Entire active statistics include atoms outside that cell until mechanical escape or permanent electronic loss. This avoids counting stopped trajectories as atoms still present. "
        "Widths use deviations from the instantaneous centroid. The origin-referenced radius and centroid displacement are reported separately.", "",
        "## Figures and files", "",
        "- [Three-panel slide](results_without_technical_noise.png) · [PDF](results_without_technical_noise.pdf). Its temperature and confinement traces use a 1 ms moving average for readability. The individual plots and exported data use the recorded samples.",
        "- [Retention](retention.png) · [Temperature](temperature.png) · [Confinement](confinement.png) · [Spatial distribution](spatial_distribution.png) · [Trajectories](trajectories.png)",
        "- [Time series](time_series.csv) · [Numerical summary](summary.json) · [Simulation script](simulate.jl) · [Plot script](plot.py)",
        "- Reproduce from this directory with `julia --threads=12 simulate.jl` followed by `python3 plot.py`. [Model source checksums](model_sources.sha256) identify the workspace physics used.",
        "- The numbered batch CSVs preserve the raw per-atom positions, velocities, states, terminal times, and event counts. Trajectory panels use fixed IDs 1, 11, …, 91.", ""])
    (ROOT/"README.md").write_text("\n".join(lines))
write_report()
