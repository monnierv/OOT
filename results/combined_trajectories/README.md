# Combined OOT trajectory study

The combined geometry adds scalar, vector, and tensor Hamiltonians from the two optical families before diagonalization. The six displaced carriers have ±5 MHz offsets relative to the three angled carrier frequencies, at relative offsets of 80, 100, and 120 MHz. Each angled pair is internally coherent with its original relative phase. Each displaced pair uses the reversed circular helicities. Test runs include state-dependent conservative force, stochastic absorption and stimulated/spontaneous emission with recoil, optical pumping, and coherent evolution of the local spinor. Auxiliary-photon scattering, shelving, repumping, and technical noise are disabled for this study.

## Run settings

| Parameter | Capture | Retention |
|---|---:|---:|
| Initial position | Uniform volume in 250–350 µm shell | Uniform volume in 30 µm sphere |
| Initial velocity | Maxwell–Boltzmann at 10 µK, zero mean | Same |
| Atoms per configuration | 100 | 100 |
| Duration | 100 ms | 100 ms |
| Mechanical timestep | 10 µs | 10 µs |
| Position and momentum output | Every 100 µs | Every 100 µs |
| Gravity in Cartesian cooling coordinates | (0, 0, −9.81) m/s² | Off |
| Auxiliary wavelength | 1479.734 nm nominal | Same |
| Angled beam waist, half-angle | 100 µm, 10 mrad | Same |
| Displaced beam waist, separation | 500 µm, 200 µm | Same |
| Cooling saturation, waist | 0.75 per beam, 5 mm | Same |
| Positive-direction cooling helicities | (+, −, −) | Same |
| Mechanical escape boundary | 1 mm radius | Same |
| Position and trajectory seeds | 41072, 19284 | Same |

The beams are active from the first step. The auxiliary-waist escape rule is disabled to permit trajectories across the outer capture region. Within each matched pair, atom positions and velocity realizations are identical. The ensemble trajectories use 16 streams with a fixed thread count.

The capture scan uses the total stationary force including gravity and the occupation-weighted conservative force on 26 directions at radii from 40 to 350 µm. Its score prioritizes the 15th percentile of inward radial force at 175–350 µm, with a weaker contribution from 40–100 µm. The retention scan uses radii of 10–37 µm. It first requires positive stiffness and damping and stable eigenvalues of the coupled position/velocity linearization at the center, then ranks by the 15th percentile of inward force. Retention candidate detunings account for the scalar shift at the origin. The capture candidate detunings are scanned in bare frequency to account for the spatially varying resonance across the sampled radii. The controls are tuned separately within the same search ranges for the powers and detunings they support. These scans select the best tested stationary scores.

Capture counts first entry into the 40 µm sphere based on saved samples. Subsequent survival counts entrants that have remained inside at all saved samples since their first entry. Recapture counts atoms that left after first entry and later reentered. Retention uses the central grating cell, with half-width 36.994 µm along each grating axis. Its sustained metric uses first exit resolved at the mechanical timestep. Instantaneous occupation and recapture use saved samples. Temperature subtracts ensemble drift. Centered RMS subtracts the cloud centroid, while RMS distance uses the physical origin. Cloud statistics are omitted for groups with fewer than two atoms.

## Reproduction

Run from the OOT repository root.

```sh
OPENBLAS_NUM_THREADS=1 julia --threads=16 results/combined_trajectories/study.jl
julia results/combined_trajectories/export.jl
python3 results/combined_trajectories/plot.py
```

Julia serialization files retain full stochastic histories and configuration. CSV files record the static scans, time series, entry/exit events, representative trajectories, and selected scattering-force maps. The plots use matching force scales within each test.

## Selected settings and results

Power columns refer to the total of the respective six-beam auxiliary family. Total auxiliary power excludes the approximately 0.246 mW of 556 nm cooling light common to all runs.

| Test | Angled (mW) | Displaced (mW) | Total auxiliary (mW) | Bare cooling detuning (kHz) | Central scalar-corrected detuning (kHz) |
|---|---:|---:|---:|---:|---:|
| Capture, combined | 2.575 | 309 | 311.575 | −750 | −12.23 |
| Capture, displaced only | 0 | 206 | 206 | −400 | +1.28 |
| Retention, combined | 38.625 | 103 | 141.625 | −2368.329 | −130 |
| Retention, angled only | 38.625 | 0 | 38.625 | −2167.686 | −130 |

| Capture outcome | Combined | Displaced only |
|---|---:|---:|
| Reached the 40 µm sphere by 100 ms | 75/100 | 22/100 |
| Median first entry among entrants | 41.4 ms | 54.1 ms |
| Inside the sphere at 100 ms | 8/100 | 0/100 |
| Stayed inside from first entry through 100 ms | 0/75 | 0/22 |
| Left and later returned at least once | 69/100 | 2/100 |
| Crossed the 1 mm mechanical escape boundary | 20/100 | 2/100 |
| Final active-cloud temperature | 10.5 µK | 25.4 µK |
| Final active-cloud centered RMS radius | 64.0 µm | 225 µm |
| Final active-cloud RMS distance from origin | 66.6 µm | 240 µm |

| Retention outcome | Combined | Angled only |
|---|---:|---:|
| Sustained in central cell at 1 ms | 78/100 | 77/100 |
| Sustained in central cell at 5 ms | 12/100 | 7/100 |
| Sustained in central cell at 10 ms | 0/100 | 1/100 |
| Sustained / instantaneous at 100 ms | 0/100 / 0/100 | 0/100 / 0/100 |
| Left and later returned at least once | 2/100 | 8/100 |
| Crossed the 1 mm mechanical escape boundary | 100/100 | 100/100 |
| Active-cloud temperature at 1 ms | 44.0 µK | 35.3 µK |

Capture combined gave more central visits and a smaller remaining cloud, with more mechanical loss and no sustained 40 µm occupancy. This compares separately tuned configurations with different total auxiliary powers. The retention force model gave minimum central stiffnesses of 2.22 × 10⁻¹⁷ and 2.26 × 10⁻¹⁷ N/m for combined and angled-only respectively, with stable linearized mechanical eigenvalues. Both had negative stationary radial damping at 26 of the 100 launch positions, evaluated with ±0.02 m/s radial velocities. The early temperature rise and negative-damping regions show why a central stability test alone is insufficient. These results do not establish the mechanism for each escaping atom. The angle-only control is a fresh simulation under the requested 100 µm waist and matched launch conditions. No final retention temperature or RMS is available because all atoms in both retention runs escaped.

The initial sampled temperature was 10.05 µK in both tests. Initial RMS distances from the origin were 305.3 µm for capture and 23.0 µm for retention. The paired initial positions and momenta were verified at the end of export. The combined Stark Hamiltonians and stationary scattering forces were independently compared with the existing static visualizer at three positions using `verify.jl`. The original longitudinal and transverse trajectory modes also passed one-step smoke tests.
