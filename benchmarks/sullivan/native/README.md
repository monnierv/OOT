# Fig. 4(b) with the state-resolved OOT model

This is a separate rerun using Sullivan’s **published physical geometry and optical parameters**. The archived ensemble remains a numerical reference. It used a different optical envelope, waist, mass constant, and stochastic event model. See the [archive reproduction and discrepancy audit](../ensemble/README.md) and the [paper](https://doi.org/10.1103/hb72-ym3s).

| Input | Value |
| --- | --- |
| Atom and internal manifolds | ¹⁷⁴Yb, ¹S₀ → ¹P₁ → ¹S₀ auxiliary upper level |
| Cooling | 399 nm, 1 cm waist, \(s=0.1\) per beam, detuning \(-\Gamma_c/2\), \(\Gamma_c=2\pi\times29.13\) MHz |
| Auxiliary | Four Gaussian quad beams, 1077.304 nm line, equal red and blue detuning magnitudes \(10\Gamma_s\), \(\Gamma_s=3.00\times10^7\,\mathrm{s^{-1}}\) |
| Auxiliary power and geometry | 2 W instantaneous total, 1 cm waist and lobe separation, 45° tilt |
| Gradient-matched MOT | Axial +10.6243 G/cm and transverse −5.3121 G/cm, determined from the optical field |
| Start | Ground state, 1 µK Maxwellian velocity distribution, 10 µm initial SD per coordinate, zero means |
| Run duration and recording | 10 ms, 10 µs mechanical maximum step and recording interval |
| Gravity | Disabled to isolate the symmetric published comparison |

The adapter builds a three-manifold atomic model and calls the same dynamic polarizability functions as the transverse OOT, including the ground and excited scalar, vector, and tensor response. It treats the validated optical modes as incoherent contributions to these interactions. In particular, no unknown spatial-mode relative phases were introduced to produce a coherent tensor interference pattern. The Hamiltonian derivatives follow from the Gaussian intensity gradient. The local force is the occupied spinor expectation of \(-\nabla H\) in energy units, including the true Zeeman force for the reference MOT.

Cooling uses dressed transition amplitudes and state-resolved directional absorption, stimulated emission, and spontaneous decay. The algorithm uses the OOT framework’s non-Hermitian jump model, emission-direction sampler, and motion integrator. For the broad-line three-component excited state, it accelerates the same no-jump evolution by factoring out common spontaneous decay and evaluating the residual matrix exponential directly. A 300-case matched-seed check agrees with the shared generic sampler on every selected event channel. The maximum jump-time difference is 1.12 fs. See [jump_check.txt](jump_check.txt). The auxiliary scattering rate is a state-dependent quantum-jump operator derived from the transition dipole strength, local laser intensity, detuning, and linewidth. Its recoil includes the incoming mode momentum and emitted photon momentum. It adiabatically eliminates the short-lived auxiliary upper state and returns to the three allowed ¹P₁ substates. The result assumes independent optical mode couplings and uses the weak-coupling approximation for that auxiliary loss channel.

The three broad-line manifolds have dimensions 1, 3, and 1, so their atomic adapter is separate from the 2- and 4-state cooling manifolds of the transverse OOT. The published quad geometry and the local Hamiltonian remain physical inputs to the sampler. The archive’s Poisson kick, Gaussian recoil diffusion, synthetic effective-field coefficient, and imposed excited fraction are absent from the native run.

For resolved switching the local field and force are refreshed at **every quad edge**, in addition to the mechanical step boundaries. At the two shortest on-times (3.33 and 33.3 ns), the default instead averages the full generator over the four active quads. It uses the averaged Hamiltonian, gives each phase’s separate photon jump operators amplitude weight \(1/2\), and retains their separate recoil channels. This implements the mean generator rather than evaluating scattering at the mean field. For the 33.3 ns phase the full 133 ns cycle exceeds the cooling lifetime, so this approximation requires an empirical check before interpreting the fast-switch points. The independent small-ensemble resolved run provides a comparison. We retain the archived definitions of axial temperature and cloud radius for comparison.

## Running

```sh
julia --threads=16 sweep.jl
julia --threads=8 validate.jl
julia jump_check.jl
python3 plots.py
```

Each condition saves its time series, per-atom standard errors for the time-averaged quantities, and event rates. The on-time, atom count, duration, step, and seed are encoded in each name. A single run can be selected with `julia --threads=8 run.jl TAU_S ATOMS DURATION_S STEP_S SEED`. Append `explicit` to resolve quad switching at rapid on-times. The geometrical time-series containment criterion uses the physical waist. The benchmark statistics include all simulated atoms.

The native calculation addresses Fig. 4(b). Fig. 4(a) concerns optical-frequency Bloch dynamics with a driven upper state. Its independent Lindblad check remains in the [Fig. 4 archive report](../ensemble/README.md).

## Diagnostics

At 33.3 ns the explicit and averaged-generator 16-atom, 1 ms runs give excited fractions 0.12498 and 0.12485 and spontaneous rates 22.87 and 22.92 MHz. Axial temperatures are \(0.887\pm0.120\) mK and \(0.770\pm0.140\) mK, and radii are \(68.6\pm9.5\) and \(65.7\pm8.0\) µm. The short control finds no resolved discrepancy at its statistical precision. The sweep marks both averaged-generator points explicitly. The averaged generator has no remaining period dependence, so the two points share one 10 ms ensemble. The separate 1 ms check above resolves 33.3 ns switching directly.

At 33.3 µs halving the mechanical step from 10 to 5 µs in another 16-atom, 1 ms check gives \(0.739\pm0.099\to0.888\pm0.127\) mK and \(72.8\pm9.9\to73.8\pm9.3\) µm. Both are within one combined SEM. The absorption rates agree to 0.021%. Different step boundaries change the random-number consumption, so matched seeds do not give matched event trajectories in this check.

The [Hamiltonian check](validation.txt) verifies that the mean of the four instantaneous Hamiltonians matches the static optical sum. The Gaussian force derivatives agree with a finite-difference check to about \(6\times10^{-11}\) relative at the test point. Each simulation asserts that its per-atom clock integrates the requested duration and that absorption, stimulated and spontaneous counts are consistent with the initial ground state and final occupation.

## Auxiliary radiation pressure

The native auxiliary beams deliver positive axial momentum. At the origin the steady state of the averaged generator gives \(F_z=+3.49\times10^{-22}\) N, almost entirely from auxiliary absorption. The emitted-photon direction has zero mean in the shared recoil model. Solving for the axial force zero gives \(z=+273.4\) µm, with local stiffness \(1.28\times10^{-18}\) N/m. At 33.3 µs the separate 12-atom centroid run gives a mean centroid of +278 µm over the final 2 ms and a centered RMS width of 89 µm. The zero-origin RMS is 292 µm over the same window. This distinction matters because the archived Fig. 4(b) radius is measured relative to the origin.

The archive adds auxiliary recoil as a zero-mean random kick. The native simulation retains directed absorption momentum, which accounts for the displaced equilibrium. The [displacement diagnostic](auxiliary_displacement.png) shows the stationary force decomposition and compares trajectories with auxiliary scattering enabled and disabled. The latter control retains all optical Stark interactions. The late centroid changes from +278 to +27.5 µm and the centered width from 89.2 to 81.8 µm. The full-run origin-referenced radius changes from 241 to 84.3 µm.

```sh
julia --threads=8 displacement.jl
python3 plots.py
```

## Native Fig. 4(b) results

| Configuration | Atom count | Native axial T (mK) | Native origin-referenced axial radius (µm) | Archived T (mK) | Archived radius (µm) |
| --- | ---: | ---: | ---: | ---: | ---: |
| Gradient-matched MOT | 100 | 0.721 ± 0.012 | 80.1 ± 2.1 | 0.868 | 55.5 |
| OOT, 33.3 µs | 100 | 0.765 ± 0.012 | 244.8 ± 4.3 | 0.852 | 55.2 |
| OOT, 667 µs | 12 | 0.823 ± 0.028 | 220 ± 12 | 1.493 | 103.1 |
| OOT, 3.33 ms | 100 | 1.356 ± 0.030 | 517 ± 11 | 1.071 | 169.1 |

The three highlighted configurations use the full 100-atom ensemble. Across the remaining settings, the exploratory sweep uses 12 atoms per point to keep the individually resolved broad-line scattering calculation tractable. All use 10 ms. Errors are SEM across atoms. The slowest condition contains fewer than one complete quad cycle over that window. The axial radius measures displacement from zero and therefore includes both the cloud width and its displacement. No archived parameters were adjusted to match these results.

- [Earlier single-series centered sweep data](comparison_centered.csv)
- [Temperature, radius, and containment versus time](native_time.png)
- [Optical force and measured centroid](auxiliary_displacement.png)
- [Numerical comparison and event rates](comparison.csv)

The [10 ms centered-width comparison](fig4b_centered_10ms.png) uses matched 100-atom native runs at 33.3 µs per quad. The native control disables auxiliary scattering and retains the Stark interactions. The Sullivan trace uses the existing archived 100-atom run. Over the final 2 ms, the mean centered axial RMS widths are 87.6 µm for native OOT, 82.7 µm for native control, and 55.6 µm for the Sullivan archive. The native centroids over that window are +267.5 µm and +3.8 µm, respectively.

The switching-time chart averages the instantaneous centered axial RMS width over the full 10 ms for the native runs and over the recorded 9.99 ms for the archive. At each time the width is `sqrt(mean((z - mean(z))²))` over atoms. The temperature keeps the archive's axial second-moment definition. Temperature error bars are atom-level standard errors. The centered widths are time-series means and are shown without error bars. The original origin-referenced radius remains in `comparison.csv`.

The centered sweep reuses the 100-atom OOT traces at 33.3 µs and 3.33 ms. The 33.3 µs trace uses seed 17405 from the matched control comparison. The other sweep points and MOT use seed 17404. The two shortest on-times share the same averaged-generator trace. The centered plot includes the 100-atom MOT baseline and keeps the 12-atom exploratory points elsewhere in the sweep.

## Paired auxiliary-scattering sweep

The current [switching-time figure](fig4b_native.png) compares two 20-atom ensembles over 10 ms at every on-time, with the same initial-distribution seed. The control disables auxiliary scattering, including its directed absorption and emission recoil, while retaining the same Stark Hamiltonian and conservative force. Both native series use the centered axial RMS width and the original axial temperature definition. Sullivan's OOT archive is shown with its original 100-atom samples. The two fastest on-times share the same cycle-averaged generator within each configuration.

```sh
julia --threads=12 paired_sweep.jl
python3 plots.py
```

The [paired data](comparison_centered_paired.csv) include the temperature standard errors. The earlier single-series results remain in `comparison_centered.csv`.
