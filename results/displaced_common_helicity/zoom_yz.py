from pathlib import Path
import sys
import matplotlib.pyplot as plt
import numpy as np

root = Path(__file__).resolve().parent
width = int(sys.argv[1]) if len(sys.argv)>1 else 80
unit = "um" if "um" in sys.argv else "nm"
label_unit = "µm" if unit == "um" else "nm"
grating = "grating" in sys.argv
plane = "grating" if grating else "yz"
stem = f"angled_{plane}_{width}{unit}"
d = np.genfromtxt(root/f"{stem}.csv", delimiter=",", names=True)
y, z = np.unique(d[f"y_{unit}"]), np.unique(d[f"z_{unit}"])
fy, fz = [1e24*d[k].reshape(len(z),len(y)) for k in ("Fy_N","Fz_N")]
a = np.hypot(fy,fz)
fig, ax = plt.subplots(figsize=(6,5.4),layout="constrained")
im = ax.pcolormesh(y,z,a,shading="auto",cmap="viridis")
if "--no-arrows" not in sys.argv:
    ix = np.arange(8,len(y)-8,12)
    sel = np.ix_(ix,ix)
    s = 6/a.max()
    ax.quiver(y[ix],z[ix],s*fy[sel],s*fz[sel],color="white",angles="xy",
              scale_units="xy",scale=1,width=.004,pivot="mid")
fig.colorbar(im,ax=ax,label="Projected scattering force (10⁻²⁴ N)")
u_label, v_label = ("u = x₍g₎", "v = (y₍g₎ + z₍g₎)/√2") if grating else ("y", "z")
ax.set(title="Angled-only scattering force",xlabel=f"{u_label} ({label_unit})",ylabel=f"{v_label} ({label_unit})",
       aspect="equal",xlim=(-width/2,width/2),ylim=(-width/2,width/2))
fig.savefig(root/f"{stem}.png",dpi=360)
fig.savefig(root/f"{stem}.pdf")
