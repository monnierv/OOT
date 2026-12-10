"""Render a short-run close-up from the dedicated atom histories."""
import argparse
from pathlib import Path
import tomllib

import matplotlib.pyplot as plt
import numpy as np

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--results", type=Path, default=Path(__file__).parent)
parser.add_argument("--log-time", action="store_true")
parser.add_argument("--retention-min", type=float, default=-3.)
parser.add_argument("--temperature-reference", type=Path)
parser.add_argument("--reference-after-ms", type=float)
options = parser.parse_args()
ROOT = options.results
config = tomllib.loads((ROOT / "configuration.toml").read_text())
with (ROOT / "center.toml").open("rb") as file:
    axes = np.asarray(tomllib.load(file)["principal_axis_vectors_rows"])
n = config["atom_count"]
duration_ms = 1e3 * config["steps"] * config["time_step_s"]
duration_label = f"{duration_ms:g}"
stem = f"results_first_{duration_label}ms"
record_dt = config["time_step_s"] * config["record_every_steps"]
time = np.arange(config["steps"] // config["record_every_steps"] + 1) * record_dt
events = np.concatenate([np.genfromtxt(ROOT / f"batch_{i}_events.csv", delimiter=",", names=True)
                         for i in range(1, 11)])
assert np.array_equal(events["atom"], np.arange(1, n + 1))

positions = np.full((n, len(time), 3), np.nan)
velocities = np.full_like(positions, np.nan)
last = np.empty(n)
for i in range(1, 11):
    trace = np.genfromtxt(ROOT / f"batch_{i}_trajectory.csv", delimiter=",", names=True)
    for atom in np.unique(trace["atom"]).astype(int):
        rows = trace[trace["atom"] == atom]
        last[atom-1] = rows["t_s"][-1]
        indices = np.rint(rows["t_s"] / record_dt).astype(int)
        on_grid = np.isclose(rows["t_s"], indices * record_dt, atol=1e-10, rtol=0)
        idx = indices[on_grid]
        positions[atom-1, idx] = np.column_stack([rows[axis + "_m"][on_grid] for axis in "xyz"])
        velocities[atom-1, idx] = np.column_stack([rows["v" + axis + "_m_s"][on_grid] for axis in "xyz"])

escaped = (events["escaped"][:, None] == 1) & (time >= last[:, None] - 1e-11)
lost = (events["lost"][:, None] == 1) & (time >= events["loss_time_s"][:, None] - 1e-11)
active = ~(escaped | lost)
assert np.isfinite(positions[active]).all()
gratings = np.array([pair["grating"] for pair in config["auxiliary_pairs"]])
inside = np.max(np.abs(positions @ gratings.T), axis=2) <= config["central_cell_half_width_m"]
central = inside & active
sustained = active & (time < events["first_exit_s"][:, None] - 1e-11)
assert np.all(sustained <= central)
x = np.where(central[..., None], positions @ axes, np.nan)
v = np.where(central[..., None], velocities @ axes, np.nan)
width = np.linalg.norm(np.nanstd(x, axis=0), axis=1) * 1e6
centroid = np.linalg.norm(np.nanmean(x, axis=0), axis=1) * 1e6
temperature = np.nanvar(v, axis=0).mean(axis=1) * config["mass_kg"] / 1.380649e-23 * 1e6
retention = np.array([mask.mean(axis=0) for mask in (sustained, central, escaped, lost)]) * 100
t = time * 1000

np.savetxt(ROOT / "time_series.csv",
           np.column_stack((t, retention.T, temperature, width, centroid)), delimiter=",",
           header="time_ms,sustained_pct,central_pct,mechanical_escape_pct,electronic_loss_pct,central_T_uK,central_centered_RMS_um,central_centroid_displacement_um",
           comments="")

plt.rcParams.update({"font.size": 13, "axes.spines.top": False, "axes.spines.right": False,
                     "pdf.fonttype": 42, "axes.grid": True, "grid.alpha": .16})
shown = slice(1, None) if options.log_time else slice(None)
reference_temperature = None
reference_after_ms = duration_ms if options.reference_after_ms is None else options.reference_after_ms
if options.temperature_reference is not None:
    reference = np.genfromtxt(options.temperature_reference, delimiter=",", names=True)
    late = reference["time_ms"] > reference_after_ms + 1e-10
    reference_temperature = reference["Tmean_central_uK"][late].mean()
    reference_radius = reference["centered_radius_central_um"][late].mean()
    assert np.isfinite(reference_temperature) and np.isfinite(reference_radius)
fig, panel = plt.subplots(3, 1, figsize=(9, 9.1), sharex=True, layout="constrained")
for y, name, color, ls in zip(retention, ("Sustained central", "In central well", "Mechanical escape", "Electronic loss"),
                              ("#2368a0", "#19836f", "#b75422", "#805893"), ("-", "--", "-", "--")):
    if np.max(y) < options.retention_min:
        continue
    panel[0].step(t[shown], y[shown], where="post", lw=2, label=name, color=color, ls=ls)
panel[0].set(ylabel="Atom retention (%)", ylim=(options.retention_min, 100 if options.retention_min > 0 else 104))
panel[0].legend(ncol=2, fontsize=10, loc="center left", frameon=False)
panel[1].plot(t[shown], temperature[shown], lw=2, color="#23364b", label="Central well")
if reference_temperature is not None:
    panel[1].axhline(reference_temperature, linestyle="--", linewidth=1.5, color="#b75422",
                    label=f"250 ms run, after {reference_after_ms:g} ms · {reference_temperature:.2f} µK")
panel[1].set_ylabel("Temperature (µK)")
panel[1].legend(fontsize=10, frameon=False)
panel[2].plot(t[shown], width[shown], lw=2, color="#23364b", label="Central · centered 3D RMS")
panel[2].plot(t[shown], centroid[shown], lw=1.5, ls="--", color="#19836f", label="Central · centroid displacement")
if reference_temperature is not None:
    panel[2].axhline(reference_radius, linestyle="--", linewidth=1.5, color="#b75422",
                    label=f"250 ms run, after {reference_after_ms:g} ms · {reference_radius:.2f} µm")
panel[2].set(xlabel="Elapsed time (ms)", ylabel="RMS confinement radius (µm)")
if options.log_time:
    panel[2].set_xscale("log")
    panel[2].set_xlim(t[1], t[-1])
    ticks = [x for x in (.01, .03, .1, .3, 1., 3., 10.) if t[1] <= x <= t[-1] + 1e-10]
    panel[2].set_xticks(ticks, [f"{x:g}" for x in ticks])
else:
    panel[2].set_xlim(0, t[-1])
panel[2].legend(fontsize=10, frameon=False)
for ext in ("png", "pdf"):
    fig.savefig(ROOT / f"{stem}.{ext}", **({"dpi": 260} if ext == "png" else {}))
plt.close(fig)

log_note = (" The chart uses a logarithmic time axis starting at the first mechanical step. The CSV retains the zero-time sample."
            if options.log_time else "")
reference_note = (f" The dashed references are {reference_temperature:.2f} µK for temperature and {reference_radius:.2f} µm for centered RMS radius. Both are averaged over timestamps after {reference_after_ms:g} ms in the 250 ms run using only atoms in the central well at each timestamp."
                  if reference_temperature is not None else "")
plot_command = f"python3 first_10ms/plot.py --results {ROOT.name}" + (" --log-time" if options.log_time else "")
if options.retention_min != -3:
    plot_command += f" --retention-min {options.retention_min:g}"
if options.temperature_reference is not None:
    plot_command += f" --temperature-reference {options.temperature_reference}"
if options.reference_after_ms is not None:
    plot_command += f" --reference-after-ms {reference_after_ms:g}"
(ROOT / "README.md").write_text(f"""# Transverse OOT · first {duration_label} ms

This is a dedicated {duration_label} ms rerun of the [250 ms configuration](../README.md). The same 100 initial draws and dynamics seeds were reused. The launch was a uniform-volume 30 µm sphere at 10 µK. Auxiliary scattering and repumping were enabled. The middle panel shows the instantaneous temperature of atoms in the central well. Every {config["record_every_steps"]} mechanical step(s) were recorded.{log_note}{reference_note}

At {duration_label} ms, {sustained[:,-1].sum()}/100 had stayed in the central well, {central[:,-1].sum()}/100 were in it, {escaped[:,-1].sum()} had mechanically escaped, and {lost[:,-1].sum()} were permanently lost electronically. The central population had a temperature of {temperature[-1]:.2f} µK and a centered 3D RMS radius of {width[-1]:.2f} µm.

[PNG]({stem}.png) · [PDF]({stem}.pdf) · [Time series](time_series.csv) · [Configuration](configuration.toml)

To reproduce from the parent results directory, run `OOT_SLIDE_OUTPUT="$PWD/{ROOT.name}" OOT_SLIDE_STEPS={config["steps"]} OOT_SLIDE_RECORD_INTERVAL={config["record_every_steps"]} julia --threads=12 simulate.jl` and then `{plot_command}`.
""")
