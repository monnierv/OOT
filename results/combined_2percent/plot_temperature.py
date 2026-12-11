from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np

root = Path(__file__).resolve().parent
powers = (412,)
colors = ("#387c59",)

def bin_temperature(time, values):
    # An exact endpoint at 200 ms belongs to the last plotted bin.
    bins = np.minimum(np.floor(time + 1e-9).astype(int), 199)
    medians = np.full(200, np.nan)
    for i in np.unique(bins):
        samples = values[(bins == i) & np.isfinite(values)]
        if samples.size:
            medians[i] = np.median(samples)
    return np.arange(200) + 0.5, medians


if __name__ == "__main__":
    fig, axes = plt.subplots(1, 2, figsize=(10.5, 4.5), sharey=True, layout="constrained")
    for ax, test, title in zip(
        axes, ("capture", "retention"),
        ("Capture · central 40 µm sphere", "Retention · central cell"),
    ):
        for power, color in zip(powers, colors):
            path = root / f"{test}_d{power}_100_19284_core_temperature.csv"
            data = np.genfromtxt(path, names=True, delimiter=",")
            assert np.isclose(data["time_ms"][-1], 200)
            for group, style in (("central", "-"), ("active", "--")):
                time, temperature = bin_temperature(data["time_ms"], data[f"{group}_T_uK"])
                ax.plot(time, temperature, style, color=color, lw=1.7)
        ax.set(title=title, xlabel="Time (ms)", xlim=(0, 200), ylim=(0, None))
        ax.grid(axis="y", alpha=.2)

    axes[0].set_ylabel("Temperature (µK)")
    legend = [Line2D([0], [0], color=c, label=f"{p} mW displaced") for p, c in zip(powers, colors)]
    legend += [
        Line2D([0], [0], color=".35", label="Closest half · central"),
        Line2D([0], [0], color=".35", ls="--", label="Closest half · active"),
    ]
    fig.legend(handles=legend, loc="outside lower center", ncol=3, frameon=False)
    fig.suptitle("Combined OOT · 2% vertical cooling imbalance · 1 ms bin medians")
    for extension in ("png", "pdf"):
        fig.savefig(root / f"temperature_comparison.{extension}", dpi=240)
