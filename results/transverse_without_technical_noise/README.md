# Transverse OOT without technical noise

## Configuration and loading

The run used 100 atoms for 250 ms. The configured 10 µK Maxwell–Boltzmann distribution has independent mean-zero velocity components. Positions were drawn uniformly by volume inside a 30 µm-radius sphere about the intended site. Initial internal states were drawn from the ground manifold by the simulation. These distributions represent the prepared molasses sample. Time zero is OOT activation with cooling beams already on. The run has no separate molasses-preparation trajectory.

The realized launch was 9.90 µK, with 23.92 µm RMS radius and 29.92 µm maximum radius. The nominal rms speed per axis was 2.21 cm/s.

The live optical defaults are 1479.734 nm nominal auxiliary wavelength, 51.5 mW total auxiliary power, 200 µm auxiliary waist, 10 mrad crossing half-angle, 0.75 cooling saturation per beam, 5 mm cooling waist, and −840 kHz bare cooling detuning. The mechanical step was 10 µs and the trajectories were recorded every 0.1 ms. No technical-noise schedule, static misalignment, or background magnetic field was applied. Gravity was off, as in the transverse default.

Run-specific inputs are 100 atoms and the 30 µm load radius. Auxiliary photon scattering and metastable repumping were explicitly enabled as requested. Both are off in the stock initializer. The default repumper is a 496.83 nm, 1 mW, 1 mm-waist linear beam at zero bare detuning. Cooling photon events and recoil, local state pumping, full Stark interactions, and the occupied-state force were active. The parameter audit compares the live transverse initializer to the actual configuration. See [configuration.toml](configuration.toml).

## Trap center

The effective detuning is **-158.42 kHz** at rest, weighted by the resolved absorption strengths and stationary ground occupations. The dressed line range is -176.66 to -144.88 kHz.

Excited-manifold fictitious-field gradient in the Cartesian cooling frame, in T/m. Rows are field components and columns are spatial derivatives.

```text
+0.9646444  -0.0001340515  -0.0002322897
+6.845777e-05  -0.4925431  +4.840695e-05
+0.0001186263  +4.840695e-05  -0.4927109
```

Gradient eigenvalues in T/m are -0.4927239, -0.4925302, +0.9646444.

| Principal axis | Restoring stiffness (N/m) | Projected velocity damping (kg/s) |
|---|---:|---:|
| 1 | 6.88e-18 | 1.7955e-21 |
| 2 | 6.8829e-18 | 1.7955e-21 |
| 3 | 1.5984e-17 | 2.0605e-21 |

Axes are eigenvectors of the symmetric restoring matrix, ordered by increasing stiffness. The shared stationary-force diagnostic includes cooling and the state-dependent Stark force. Auxiliary recoil and temporary shelving enter trajectory evolution. The complete matrices and axis vectors are in [center.toml](center.toml).

## Retention and events

| Outcome | Count and 95% binomial CI |
|---|---:|
| Sustained central at 1 ms | 97/100 (91.5–99.4% CI) |
| Sustained central at 10 ms | 95/100 (88.7–98.4% CI) |
| Sustained central at 100 ms | 75/100 (65.3–83.1% CI) |
| Sustained central at 250 ms | 53/100 (42.8–63.1% CI) |
| Central occupation at 250 ms | 58/100 (47.7–67.8% CI) |
| Mechanical escape at 250 ms | 28/100 (19.5–37.9% CI) |
| Permanent electronic loss at 250 ms | 0/100 (0.0–3.6% CI) |

The 250 ms slide includes a constant-hazard fit to sustained central retention, S(t) = exp(−t/τ), with τ = 386 ms (95% count-based interval 290–525 ms). The likelihood uses 47 first failures and 18.120 atom·s at risk. Atoms remaining in the central well at 250 ms are right-censored.

Observed 13 shelving events and 13 returns to the cooling cycle after shelving. At the final sample, 0 active atoms were in the metastable manifold. The default repumper uses the two modeled return branches and zero unmodeled permanent branching.

| Event rate per active atom (s⁻¹) | All active exposure | Sustained-central cohort |
|---|---:|---:|
| Cooling absorption | 3.55e+05 [3.42e+05, 3.66e+05] | 3.85e+05 [3.85e+05, 3.86e+05] |
| Cooling spontaneous scattering | 2.79e+05 [2.71e+05, 2.87e+05] | 3e+05 [3e+05, 3.01e+05] |
| Cooling stimulated emission | 7.56e+04 [7.15e+04, 7.91e+04] | 8.49e+04 [8.46e+04, 8.52e+04] |
| Auxiliary scattering | 6.35 [5.25, 7.57] | 7.32 [5.75, 8.92] |

Rates divide counts accumulated across the full run by atom-time before mechanical escape or permanent loss, with atom-level bootstrap intervals. The sustained-central column selects trajectories that remained inside the central well throughout 250 ms.

## Temperature and confinement

Averaging interval is **25–250 ms**. The selection compares each 25 ms block against the final 50 ms mean in both central temperature and centered radius using a 20% tolerance. The first qualifying suffix met this criterion. The tested block means are saved in [summary.json](summary.json).

| Observable | Central population | Entire active ensemble |
|---|---:|---:|
| Mean 3D temperature (µK) | 8.17 [8.07, 8.27] | 8.27 [8.17, 8.36] |
| Axis 1 temperature (µK) | 7.78 [7.68, 7.88] | 7.86 [7.76, 7.95] |
| Axis 2 temperature (µK) | 7.89 [7.79, 7.99] | 8 [7.9, 8.1] |
| Axis 3 temperature (µK) | 8.83 [8.67, 9] | 8.95 [8.78, 9.12] |
| Axis 1 centered width (µm) | 4.31 [4.25, 4.37] | 19.4 [14.9, 23.9] |
| Axis 2 centered width (µm) | 4.3 [4.24, 4.35] | 19.9 [15.6, 24.1] |
| Axis 3 centered width (µm) | 3.65 [3.55, 3.74] | 20.7 [17.1, 24.4] |
| Centered 3D RMS radius (µm) | 7.15 [7.04, 7.25] | 34.9 [28.9, 40.8] |
| Centroid displacement (µm) | 0.77 [0.678, 0.862] | 2.42 [0.707, 4.13] |
| Origin-referenced 3D RMS radius (µm) | 7.2 [7.1, 7.3] | 34.9 [28.9, 40.9] |

Thermal and spatial intervals are point estimates ±1.96 bootstrap standard errors, bounded at zero. Resampling entire trajectories preserves temporal correlations. Temperatures use the population velocity variance after subtracting the instantaneous mean. The 3D temperature is the mean of the three component temperatures. Central statistics use all atoms currently in the central cell, including returns. Entire active statistics include atoms outside that cell until mechanical escape or permanent electronic loss. This avoids counting stopped trajectories as atoms still present. Widths use deviations from the instantaneous centroid. The origin-referenced radius and centroid displacement are reported separately.

## Figures and files

- [Three-panel slide](results_without_technical_noise.png) · [PDF](results_without_technical_noise.pdf). Its temperature and confinement traces use a 1 ms moving average for readability. The individual plots and exported data use the recorded samples.
- [Retention](retention.png) · [Temperature](temperature.png) · [Confinement](confinement.png) · [Spatial distribution](spatial_distribution.png) · [Trajectories](trajectories.png)
- [Time series](time_series.csv) · [Numerical summary](summary.json) · [Simulation script](simulate.jl) · [Plot script](plot.py)
- Reproduce from this directory with `julia --threads=12 simulate.jl` followed by `python3 plot.py`. [Model source checksums](model_sources.sha256) identify the workspace physics used.
- The numbered batch CSVs preserve the raw per-atom positions, velocities, states, terminal times, and event counts. Trajectory panels use fixed IDs 1, 11, …, 91.
