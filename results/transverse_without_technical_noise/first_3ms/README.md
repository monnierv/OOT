# Transverse OOT · first 3 ms

This is a dedicated 3 ms rerun of the [250 ms configuration](../README.md). The same 100 initial draws and dynamics seeds were reused. The launch was a uniform-volume 30 µm sphere at 10 µK. Auxiliary scattering and repumping were enabled. The middle panel shows the instantaneous temperature of atoms in the central well. Every 1 mechanical step(s) were recorded. The dashed references are 8.15 µK for temperature and 7.12 µm for centered RMS radius. Both are averaged over timestamps after 3 ms in the 250 ms run using only atoms in the central well at each timestamp.

At 3 ms, 96/100 had stayed in the central well, 97/100 were in it, 0 had mechanically escaped, and 0 were permanently lost electronically. The central population had a temperature of 7.92 µK and a centered 3D RMS radius of 6.69 µm.

[PNG](results_first_3ms.png) · [PDF](results_first_3ms.pdf) · [Time series](time_series.csv) · [Configuration](configuration.toml)

To reproduce from the parent results directory, run `OOT_SLIDE_OUTPUT="$PWD/first_3ms" OOT_SLIDE_STEPS=300 OOT_SLIDE_RECORD_INTERVAL=1 julia --threads=12 simulate.jl` and then `python3 first_10ms/plot.py --results first_3ms --retention-min 90 --temperature-reference time_series.csv`.
