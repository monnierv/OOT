# Matched combined OOT trajectories at 2% vertical imbalance

The displaced/angled powers and bare 556 nm detunings are 206/0.5 mW at −450 kHz, 309/2.0 mW at −710 kHz, and 412/2.0 mW at −930 kHz. The waists are 500 µm displaced and 120 µm angled. Displaced separation is 200 µm. Each trajectory keeps constant auxiliary power, detuning and cooling intensities. Cooling beams along physical +z and −z have factors 1.02 and 0.98 times the nominal per-beam power, respectively. Gravity acts along −z. The nominal cooling saturation before redistribution is 0.75. Technical noise and background magnetic field are zero.

All runs use 100 atoms, a 10 µs mechanical timestep, 100 µs recorded samples, and a 200 ms horizon. The uniform-volume capture shell spans 250–350 µm; the uniform-volume retention sphere extends to 30 µm. Both launch at 10 µK nominal Maxwell–Boltzmann temperature. The position seed is 41072 and the trajectory seed is 19284. Runs use eight Julia threads to keep the random-stream partition consistent. Absorption, stimulated emission, spontaneous emission, recoil, optical pumping, auxiliary photon jumps, and state-dependent conservative forces are active. Shelved atoms are tracked mechanically without repumping. There is no auxiliary-waist cutoff; permanent mechanical escape occurs at the 1 mm boundary.

The exact 2% stationary diagnostics were calculated before trajectories. They use 26 angular samples per shell and measure the contiguous radius about the shifted mechanical equilibrium. The minimum and median outer radial forces are over 130 points on the 250–350 µm shells about the origin. The fitted mechanical eigenvalues are from the complete position–velocity linearization.

| Displaced power | Angled power | Bare detuning | Equilibrium displacement | Principal stiffnesses (10⁻¹⁸ N/m) | Principal damping (10⁻²¹ kg/s) | Largest real mechanical eigenvalue (s⁻¹) | Contiguous inward radius |
|---:|---:|---:|---:|---|---|---:|---:|
| 206 mW | 0.5 mW | −450 kHz | 2.60 µm | 0.281, 0.282, 0.390 | 1.775, 2.010, 2.010 | −143 | 350 µm |
| 309 mW | 2.0 mW | −710 kHz | 0.659 µm | 1.030, 1.030, 1.233 | 1.831, 2.135, 2.135 | −518 | 350 µm |
| 412 mW | 2.0 mW | −930 kHz | 0.395 µm | 1.311, 1.312, 2.033 | 2.589, 2.609, 2.609 | −534 | 325 µm |

The 412 mW configuration has inward total force at 129 of 130 sampled outer points at exactly 2% imbalance. Its 350 µm expectation was not reproduced. Full equilibrium coordinates, eigenvalues and shell-summary forces are in `stationary.csv`; the matrices are in `stationary.jls`.

Capture plots give cumulative entry into the 40 µm sphere and instantaneous occupancy. Continuous retention uses the central grating cell and records first exit at the mechanical step. The time-series files also include continuous residence after first entry within the 40 µm sphere and the instantaneous 10, 20, 30 and 40 µm counts. Residence intervals ending at the simulation horizon are right-censored. Temperature and both RMS measures are reported for the active and central subsets separately. No trajectory result from another power, detuning or imbalance is substituted.

Run from the OOT repository root with `OPENBLAS_NUM_THREADS=1 MPLBACKEND=Agg julia --threads=8 results/combined_2percent/study.jl`. Each completed case is checkpointed and the comparative figures are refreshed as cases finish. The earlier experiments use separate data directories and batches.
