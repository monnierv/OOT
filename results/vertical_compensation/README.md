# Vertical cooling-beam gravity compensation

Use `vertical_cooling_imbalance=ε` in `OOT.initialize_oot`. The code finds the cooling beam most closely aligned with physical up and its opposing partner. It sets their input powers to their mean pair power times (1+ε) and (1-ε), preserving their combined power. The power changes enter the dressed-state optical jump operators, including their effect on steady-state occupations and stimulated emission. Polarizations, frequencies, and recoil directions are preserved. Zero is the default.

The study retains the 120 µm angled waist, 500 µm displaced waist, 200 µm separation, 1479.734 nm auxiliary wavelength, 10 mrad angled half angle, and common cooling helicities. Gravity is along negative Cartesian cooling z. Technical noise and background magnetic fields are zero. Scattering, the state-dependent conservative force, recoil and optical pumping are enabled in the eventual trajectories. The nominal six-beam saturation is 0.75 per beam before redistribution. Auxiliary scattering remains resolved in trajectories; the stationary density calculation uses the cooling jump operators.

## Reference sweeps

The 1 percentage-point reference scan includes 0–25%. Shell statistics use 26 directions and the five outer radii from 250 to 350 µm. The contiguous inward radius is measured about the shifted equilibrium and requires inward force on each sampled shell before the first failure. The secondary-root scan uses 78 initial guesses and reports roots more than 40 µm from the primary one. Undetected narrow basins are possible. The force profiles use the physical Cartesian z coordinate. The equilibrium eigenvalues, positions and matrices are in `initial_mechanics.csv`.

| Displaced (mW) | Angled (mW) | Bare detuning (kHz) | Imbalance for zero net force at origin | Imbalance for added upward force = weight at z = −300 µm | Net force at origin at that latter imbalance |
|---:|---:|---:|---:|---:|---:|
| 206 | 3.0 | −560 | 1.64% | 6.06% | +7.50 × 10⁻²⁴ N |
| 309 | 2.0 | −710 | 1.61% | 7.09% | +9.50 × 10⁻²⁴ N |
| 412 | 0.5 | −860 | 1.63% | 8.22% | +11.27 × 10⁻²⁴ N |

Values are interpolated between the sampled imbalances. Matching the added radiation pressure to the atomic weight at one outer position does not mean zero total force there. The balanced trap already exerts an upward net force below the center.

## Expanded scan and validation

The coarse scan covers all three displaced powers, all 17 angled powers and the eight imbalance presets, sampling bare detuning every 40 kHz with the previous range endpoints included. It uses a reduced angular and radial sample for screening. The refinement evaluates ±10 kHz, ±0.5 mW and ±1 percentage point around representative coarse Pareto points. It also evaluates a balanced comparison at each refined optical setting. Fine calculations use 26 directions per shell. The same local Stark matrices, Stark eigenstates and conservative derivatives are reused across detunings and imbalance presets at each fixed shell point where the auxiliary optics are identical. Near-equilibrium derivatives and gravity-shifted roots are recomputed for each setting.

The Pareto scan ranks weakest stiffness, outer median and minimum inward force, outer inward fraction, contiguous radius and sag. A secondary-root check is included for shortlisted settings. The heatmap color limits match the previous gravity-frontier study. Each coarse heatmap cell displays the stable imbalance preset with the longest sampled contiguous radius, breaking ties by weakest outer force and then stiffness.

Each finalist is scheduled for 100 atoms over 200 ms in capture and retention, with the same initial positions and momenta across gravity/bias controls. Capture loading is uniform by volume in a 250–350 µm shell. Retention loading is uniform by volume within 30 µm. Both have 10 µK nominal Maxwell–Boltzmann velocities. State histories, recoil, auxiliary photon scattering, shelving, time series and residence times use the checkpointed OOT trajectory framework. Gravity-on balanced and gravity-off balanced controls use the same optical setting as the biased run. Earlier study outputs and active batches are kept separate.

## Expanded stationary results

The expanded sweep produced 7,344 coarse samples and 390 full-resolution refinement points. With sag ≤12 µm, positive weakest outer radial force and a contiguous inward radius of at least 300 µm, the largest verified nonzero angled power rose from 2.0 mW on the previous full balanced grid to 2.5 mW in the refined biased sample. The strongest stiffness in that category rose from 1.02 to 1.27 × 10⁻¹⁸ N/m. No refined result met both that radius criterion and the 2 × 10⁻¹⁸ N/m stiffness target.

| Trajectory case | Displaced (mW) | Angled (mW) | Bare detuning (kHz) | Imbalance | Sag (µm) | Weakest stiffness (10⁻¹⁸ N/m) | Contiguous radius (µm) | Secondary roots found |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| v1 | 206 | 0.5 | −450 | 1.5% | 0.517 | 0.283 | 350 | 0 |
| v2 | 412 | 2.0 | −930 | 5% | 4.21 | 1.27 | 350 | 1 |
| v3 | 309 | 8.0 | −970 | 16% | 4.80 | 4.35 | 20 | 10 |

At fixed v1 optics, the imbalance moves the equilibrium from 10.3 to 0.52 µm from the origin. At v2, it changes the weakest outer inward force from −0.804 to +0.157 × 10⁻²⁴ N and extends the sampled contiguous region from 300 to 350 µm. At v3, it makes every sampled outer direction inward while shrinking the contiguous region from 40 to 20 µm. The matching zero-gravity symmetric calculation also gives only 40 µm at v3. That limit persists in the absence of gravity and reflects spatial force reversals. Full matched comparisons are in `matched_stationary.csv`.

The new trajectory batch is logged separately in `trajectory_progress.log`. The stationary improvements do not establish capture or residence in the stochastic simulation.

New biased trajectory runs use ε = 0.02, a power factor of 1.02 upward and 0.98 downward. Their output is in `imbalance_2percent/`, separate from the in-flight optimized-imbalance batch. The initial temperature remains 10 µK.
