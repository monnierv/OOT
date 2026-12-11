# Time-independent combined OOT at 120 µm angled waist

This study uses 1479.734 nm nominal auxiliary wavelength, 10 mrad half-crossing angles, original angled relative phases, six frequency-separated displaced beams with reversed circular helicities, and (+, −, −) cooling helicities. Total displaced power is 206 mW, with 500 µm waist and 200 µm separation. The angled waist is 120 µm. All trajectory configurations use gravity along the negative Cartesian cooling z axis, zero magnetic background and technical noise, 0.75 cooling saturation per beam, and a 5 mm cooling waist. Both auxiliary families contribute to the full Stark Hamiltonian.

The trajectory model uses a 10 µs mechanical timestep and resolves cooling absorption, stimulated emission, spontaneous emission and photon recoil within it. The resolved auxiliary scattering operator adds the incoherent carrier rates, with coherent interference within each angled pair. The existing ³D₂ hyperfine line strengths, linewidths and branching ratios determine photon rates and decay; both families supply their own photon momentum. Metastable atoms propagate mechanically with no repumper. The 1 mm mechanical escape rule replaces the auxiliary-waist cutoff. No interaction between atoms or density-dependent loss is modeled.

## Stationary scan

The initial grid covers 9 angled powers and 33 bare detunings. Local refinements at 5 kHz increments bring the total to 351 tested settings. Force-map arrows show scattering force. Stability uses the occupation-weighted conservative force, scattering, and gravity. Each shell uses 26 directions, with velocity differences evaluated at ±0.01 m/s. Outer-shell scores refer to 250, 300, and 350 µm. The stationary model used to rank settings neglects the rare auxiliary jump channels in the stationary density solve; the trajectories retain them. Matrices and all eigenvalues are in `central_mechanics.csv` and `stationary.jls`. A failed central root search is flagged in `stationary.csv`. `secondary_equilibria.csv` reports distinct stable roots found from finite multistart sampling outside 40 µm and within 350 µm. That numerical search cannot rule out unsampled equilibria.

| Case | Angled power (mW) | Total auxiliary (mW) | Bare cooling detuning (kHz) | Scalar-corrected center (kHz) | Weakest stiffness (10⁻¹⁸ N/m) |
|---|---:|---:|---:|---:|---:|
| p1 | 0 | 206 | −435 | −33.72 | 0.0913 |
| p2 | 2 | 208 | −510 | −35.44 | 0.967 |
| p3 | 6 | 212 | −660 | −38.90 | 2.92 |
| p4 | 10 | 216 | −810 | −42.36 | 5.03 |
| p5 | 14 | 220 | −975 | −60.81 | 7.89 |

At each power band the selected point required a resolved, linearly stable central root and was ranked on weakest stiffness, outer median radial scattering, and the fraction of both inner and outer samples that were inward and damped. The table comprises stationary candidates, with trajectory performance measured separately. `outer_gravity.csv` compares the outer stationary radial force after adding gravity and the occupation-weighted conservative force.

## Trajectory and loading outputs

The baseline uses 100 atoms, matched seeds 41072 and 19284, 200 ms, a uniform-volume 250–350 µm shell for capture, and a uniform-volume 30 µm sphere for retention. The Maxwell–Boltzmann distribution has nominal 10 µK and zero mean. Positions and momenta are sampled every 100 µs for analysis. Residence and entry speed use saved samples, and visits in progress at the horizon are right-censored. Sustained central grating-cell retention uses first exit at the mechanical step. Temperature uses velocity variance around the sample mean. Centered cloud RMS and RMS from the physical center are stored for both active and central subsets, alongside counts and escape. Decreasing active-cloud RMS in the presence of escape is not a measure of compression.

The continuous-loading stage uses 250 atoms/s for 400 ms. Each injected atom has an independent birth time offset applied to its age-coordinate trajectory; there are no interactions between cohorts. The output distinguishes arrivals in the last 10 ms from previously arrived atoms. The population therefore describes this independent-atom injection model, not an experimentally attainable steady-state atom number. The leading trajectory setting is scheduled for 1,000 atoms with each of two additional seeds.

`workflow.sh` orchestrates scanning, equilibrium search, trajectory comparisons, analysis, and follow-up. Completed trajectory files are checkpointed by setting, ensemble size and seed. Each summary row corresponds to a saved run. Figures are emitted in PNG and PDF.

## First completed comparison

At 6 mW angled power and −660 kHz, 21/100 shell-loaded atoms entered 40 µm. The median first entry was 87.1 ms and the median entry speed was 45.5 mm/s. The median and maximum recorded visit durations were 1.9 and 14.3 ms. Peak instantaneous occupations within 10, 20, 30 and 40 µm were 2, 2, 3 and 4 atoms. No atom was inside 40 µm at 200 ms. Of the 48 atoms still active, 34 finished within 20 µm of a secondary stationary root. The trajectory sampled 47 auxiliary scattering events and five shelving events.

In the matched retention run, no atom stayed continuously in the central grating cell for 200 ms. One ended in the cell, within 20 µm of the origin. Twenty-one crossed the mechanical escape boundary. The other surviving atoms outside the cell contribute neither to the central temperature nor to its RMS. A final central temperature and RMS are undefined under the two-atom reporting threshold.

This setting did not meet the simultaneous capture and confinement objective. The other baseline cases and the longer follow-up stages have separate checkpoints.
