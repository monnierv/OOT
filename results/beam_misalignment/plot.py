from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
import numpy as np

root = Path(__file__).resolve().parent
data = np.genfromtxt(root / "force_maps.csv", delimiter=",", names=True)
u, v = (np.unique(data[key]) for key in ("u_um", "v_um"))
fields = [
    tuple(1e24 * data[f"{mode}_{axis}_N"].reshape(v.size, u.size) for axis in ("u", "v"))
    for mode in ("aligned", "shifted")
]
magnitudes = [np.hypot(*components) for components in fields]
peak = max(magnitude.max() for magnitude in magnitudes)
floor = 1e-4 * peak
norm = LogNorm(vmin=floor, vmax=peak)

fig, axes = plt.subplots(1, 2, figsize=(10.6, 5), sharex=True, sharey=True, layout="constrained")
sample = np.arange(5, u.size - 5, 10)
points = np.ix_(sample, sample)
for ax, title, (fu, fv), magnitude, center in zip(
    axes, ("Aligned", "Angled beams shifted by +200 µm"), fields, magnitudes, (0, 200)
):
    heat = ax.pcolormesh(u, v, np.maximum(magnitude, floor), cmap="viridis", norm=norm, shading="auto")
    normed = np.where(magnitude[points] >= floor, magnitude[points], np.nan)
    ax.quiver(u[sample], v[sample], 15 * fu[points] / normed, 15 * fv[points] / normed,
              color="white", angles="xy", scale_units="xy", scale=1, width=0.003)
    ax.scatter(0, 0, marker="+", color="white", s=75, linewidth=1.8, zorder=4)
    if center:
        ax.scatter(center, 0, marker="x", color="#ffb87c", s=65, linewidth=1.8, zorder=4)
    ax.set(title=title, xlabel="u = x₍g₎ (µm)", aspect="equal",
           xlim=(-500, 500), ylim=(-500, 500))
axes[0].set_ylabel("v = (y₍g₎ + z₍g₎)/√2 (µm)")
fig.colorbar(heat, ax=axes, label="Projected scattering force (10⁻²⁴ N)")
fig.suptitle("Combined OOT at −1050 kHz bare cooling detuning")
for suffix in ("png", "pdf"):
    fig.savefig(root / f"scattering_force_200um_offset.{suffix}", dpi=260)
