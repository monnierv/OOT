# Combined OOT under gravity

The study uses the existing combined optical Hamiltonian, a 120 µm angled waist, 500 µm displaced waist, 200 µm separation, 1479.734 nm nominal wavelength, and 10 mrad angled half crossing angle. It retains the common cooling helicities, original angled relative phases and reversed displaced helicities. Technical noise and background magnetic fields are zero. Gravity is −9.81 m/s² along Cartesian cooling z.

The requested initial grid is 0–8 mW angled in 0.5 mW increments and −850 to −400 kHz bare cooling detuning in 10 kHz increments. At elevated displaced powers the red edge is extended by the additional differential scalar shift at the origin, rounded to 10 kHz. The four displaced powers are 206, 309, 412 and 618 mW.

The two force columns use the stationary dressed-state populations. Total force adds gravity and the occupation-weighted Stark-gradient force. Shell values use 26 angular samples per radius from 20 to 350 µm. The reported contiguous radius is the largest successive sampled shell around the gravity-shifted equilibrium on which all samples point inward. Upward force is the maximum positive cooling-z force sampled on the shells. The auxiliary jump process is included in trajectories; the stationary density calculation used to rank cases uses the cooling jump operators. The equilibrium search is confined to 75 µm of the origin. Unresolved cases are flagged in the CSVs. Full central matrices and eigenvalues are saved in the Julia files.

The first Pareto pass uses minimum central stiffness, outer median and minimum inward force, fraction of sampled outer directions with inward force, sag, and total auxiliary power. The second pass tests secondary equilibria on a power-stratified subset of near-origin Pareto representatives and includes their count and contiguous inward radius. The secondary search uses 78 initial points and resolves distinct stable roots outside 40 µm from the central equilibrium and within 350 µm of the origin. Finite sampling cannot rule out other basins. `matched_center_checkpoints.csv` contrasts displaced powers at fixed scalar-corrected central detuning.

The trajectory stage uses constant optics for 200 ms with 100 atoms per setting. Capture and retention draw from uniform-volume 250–350 µm shells and 30 µm spheres respectively, at 10 µK. Runs use matched seeds, the full state-dependent conservative force, intrinsic cooling recoil, and auxiliary photon jumps. The escape boundary is 1 mm and the mechanical timestep is 10 µs. The same trajectories report instantaneous occupation, uninterrupted retention, visits, and right-censored residence durations. Temperature and RMS are reported for both active and central subsets. The two best paired trajectory settings are rerun without gravity using the same initial ensembles.

`workflow.sh` runs the full study and can resume safely from completed per-power stationary caches and per-run trajectory checkpoints. Figures are PNG and PDF.

## Stationary results

The 5,559-point scan produced 117 nondominated settings before secondary-equilibrium screening. The Pareto set contained 85 points at 206 mW, 31 at 309 mW, one at 412 mW, and none at 618 mW.

The table gives the stiffest stable setting at each displaced power with nonzero angled power, sag at most 12 µm, and inward force on all 130 sampled directions at 250–350 µm. The 618 mW row instead gives the largest weakest-direction force among stable settings with sag at most 12 µm. Forces in this table include gravity and conservative forces.

| Displaced (mW) | Angled (mW) | Bare detuning (kHz) | Sag (µm) | Weakest stiffness (10⁻¹⁸ N/m) | Outer median (10⁻²⁴ N) | Outer minimum (10⁻²⁴ N) | Outer inward (%) | Contiguous inward radius (µm) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 206 | 3.0 | −560 | 1.65 | 1.68 | 6.28 | +0.010 | 100 | 40 |
| 309 | 2.0 | −710 | 2.71 | 1.02 | 8.03 | +0.162 | 100 | 350 |
| 412 | 0.5 | −860 | 6.49 | 0.417 | 9.50 | +0.068 | 100 | 325 |
| 618 | 0.5 | −1250 | 6.20 | 0.0833 | 6.50 | −1.14 | 96.9 | 275 |

The counts meeting the all-inward, small-sag criterion are 56, 23, 4, and 0. Moderate increases in displaced power can improve the outer force or extend the contiguous inward region after retuning, with a corresponding loss of stiffness. At fixed 2 mW angled power and −80 kHz effective central detuning, the median local outer detuning goes from −285 kHz at 206 mW to −561 kHz at 618 mW. The median net outer restoring force falls from 6.46 to 4.03 × 10⁻²⁴ N, despite the increase in auxiliary power and a modest increase in the central stiffness. This measures the penalty of compensating the extra scalar shift at the center.

The multistart checks in `all_inward_reference_roots.csv` found eight, three, zero, and zero secondary roots for the respective rows in the table. “Zero found” describes the finite search. The 309 mW, 2 mW angled point is therefore a useful stationary compromise, with a larger weak-direction force margin and fewer detected secondary roots than the stiffest all-inward 206 mW point. It lies outside the first Pareto set because that pass ranks the outer shell summaries and does not use the contiguous-radius or secondary-root criteria for points outside its shortlist. It should be distinguished from the stiffer 309 mW trajectory candidate below.

## Trajectory settings selected from the screened frontier

| Case | Displaced (mW) | Angled (mW) | Bare detuning (kHz) | Inward outer directions (%) | Secondary stable roots found |
|---|---:|---:|---:|---:|---:|
| g1 | 206 | 2.5 | −540 | 100 | 8 |
| g2 | 309 | 3.5 | −790 | 96.2 | 8 |
| g3 | 206 | 1.0 | −450 | 100 | 3 |
| g4 | 206 | 1.5 | −480 | 100 | 4 |
| g5 | 206 | 8.0 | −770 | 78.5 | 10 |

The trajectory batch begins with g1. The gravity-off repeats are selected from the completed paired simulations. `trajectory_progress.log` lists live progress and `summary.csv` is updated after each completed pair.
