# Common cooling helicity scan

The six cooling beams use fixed positive-direction helicities (+, −, −) along x, y, z. The counterpropagating partner on each axis has the opposite assignment. The scan tests eight displaced-helicity masks and eight angled π-phase masks, for 64 combinations. Bit 0 is pair 1, bit 1 is pair 2, and bit 2 is pair 3. Each independent case is evaluated once per mask. Equilibria are searched from the nominal origin within 40 µm. The acceptance test requires a resolved equilibrium, positive eigenvalues of the symmetric stiffness and damping matrices, and negative real parts of all six mechanical eigenvalues.

**The sole combination that passed in all three modes was to flip all three displaced auxiliaries and leave all angled relative phases at zero.** The combined calculation sums the dressed Stark Hamiltonians before solving for the stationary scattering force. Each configuration uses a scalar-corrected central detuning of −130 kHz. Cooling frequency is the only parameter retuned between optical configurations. The auxiliary optics retain the 100 µm angled waist at 51.5 mW and the 500 µm displaced waist at 206 mW, both at 1479.734 nm nominal wavelength, with 200 µm displaced-pair separation. The minimum beat frequency between independent optical groups in the two families is 5 MHz. Coherence is retained within each angled pair.

| Configuration | Bare detuning (kHz) | Equilibrium shift (µm) | Principal stiffness (N/m) | Principal damping (10⁻²¹ kg/s) | Slowest mechanical decay (s⁻¹) |
|---|---:|---:|---|---|---:|
| Angled | −2846.915 | 0 | 2.905e−17, 2.906e−17, 9.094e−17 | 2.111, 2.111, 3.160 | 3718 |
| Displaced, all flipped | −531.285 | 0.0921 | 9.746e−20, 9.750e−20, 2.155e−19 | 2.343, 2.343, 2.554 | 41.8 |
| Combined | −3248.200 | 0.000257 | 2.803e−17, 2.805e−17, 8.753e−17 | 2.030, 2.031, 3.113 | 3577 |

The sampled inward-only region was contiguous through 35 µm for both angled and combined cases, with outward directions first appearing on the 40 µm shell. Displaced alone was inward and radially damped in all 110 sampled directions on every shell through 250 µm. At 200 µm, the combined case was inward and radially damped in 90% of directions, compared with 57.3% for angled alone. The shell metrics concern stationary forces and local radial damping. The central stability test uses all entries of the force Jacobian and velocity-damping matrix.

[Full matrices and equilibrium eigenvalues](diagnostics.toml) · [64-case scan](scan.csv) · [Vector maps](scattering_force_maps.png) · [Radial curves](radial_restoring.png) · [Raw radial data](radial.csv)

Halving the derivative steps changed the central stiffness matrices by at most 0.30% and damping by at most 5.3 × 10⁻⁶ relative. The stability ranking is unchanged by these numerical differences.

Run from the repository root:

```sh
OPENBLAS_NUM_THREADS=1 julia --threads=12 results/displaced_common_helicity/study.jl
python results/displaced_common_helicity/plot.py
```
