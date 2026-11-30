# Optical physics review

The review covers the active `OOT/` checkout. The sibling `old/` directory contains archived copies. The calculation uses SI internally. Inputs explicitly named as frequencies in Hz are ordinary frequencies, angular frequencies are in rad/s, Einstein A coefficients and scattering rates are in s⁻¹, and mechanical energies are in joules.

## Current 3D simulation

The current experiment uses a common fictitious field referenced to the ground manifold with αv = 1.649 × 10⁻³⁶ SI, gF,g = −0.000536, and gF,e = 0.995. For the same mF, the excited Zeeman energy magnitude is 1,856 times the ground value. The 556 nm rates use ΔE ≈ Ue, while the conservative force uses the occupied state's energy. The common field is a model assumption. Its ground-state calibration is distinct from the earlier comparisons that assigned independent Stark polarizabilities to the two manifolds.

At 10 mrad the peak axial excited-state shift reaches about 653 kHz and the fixed-state optical depth scale is about 63 µK. With equal-power auxiliary pairs, the transverse spin gratings could reverse the axial scattering bias away from the central axis. The current experiments keep the x pair at 50,000 W/m² and lower each transverse pair to 0.5 W/m². The stationary x force then points toward the origin at all 54 sampled off-axis and on-axis points in the central cell, compared with 36 of 54 at equal powers, for both angles. Each excited-state optical force was verified against the numerical derivative of its own potential. The reduced transverse power weakens the transverse potential, and no robust central 3D equilibrium was found in these two cases.

In an earlier equal-power scan, a 0.5 rad half-angle and 500 W/m² per pair produced a stable mean-force equilibrium, with an axial escape-work estimate of 0.024 µK. In 20 trials initialized at rest at that equilibrium, the median first exit from a sphere of radius half the lattice period was 0.14 ms.

The simulation evolves all three position and momentum components. Six 556 nm molasses beams form counterpropagating pairs along x, y, and z. The rate calculation projects each beam's circular polarization onto the fixed x quantization axis and uses the velocity component along that beam. Spontaneous emission adds recoil in all three directions.

Six 1000 nm Gaussian beams form three gratings with wavevector differences along x, y, and z. All three pairs cross at the origin and use the same half-angle. The x grating retains its z propagation bisector. The y and z gratings use x as their propagation bisector so both have an optical spin component along the fixed quantization axis. Each pair has a combined waist intensity of 50,000 W/m² by default. Interference is included within each coherent pair, and the pairs are independently summed. The auxiliary Stark energy and its gradient are evaluated at the full atomic position. Auxiliary scattering is disabled in the experiments.

Initial positions and velocities are independently sampled in each Cartesian direction. The default thermal velocity standard deviation is 0.25 m/s per axis. Escape is evaluated using the distance from the origin. Temperature is reported by axis and as the mean of the three axis temperatures. The figures show x versus time, x versus axial velocity, and final x. Their potential-well markers are computed on the central axis as a reference for the projected trajectories.

In the earlier 3D runs with a single pair at each wavelength, only 1 of 20 atoms stayed within the 1 m radius in each configuration, and the transverse endpoint temperatures exceeded 1 mK. Endpoint statistics include escaped atoms at the times they crossed the boundary.

## Effective trap depth after the vector-shift comparison

At the 10 mrad half-angle, **ground-only was the only one of the four vector-shift cases with a nearby 3D equilibrium whose stability survived numerical refinement**. To estimate its depth, I found the neighboring stationary-force saddles in the positive and negative directions along each axis and integrated the negative zero-velocity mean force from the equilibrium to each saddle along a straight path. This is a stationary escape-work estimate. The stochastic trajectory also includes optical pumping and photon recoil.

| Escape direction | Stationary escape work divided by kB | Fixed-state optical barrier on the same path divided by kB |
|---|---:|---:|
| x | 0.001015 µK | 0.01125 µK |
| y or z | 0.05129 µK | 1.125 µK |

The smallest tested barrier is along x, **about 1 nK**, versus a final axial temperature of 26.5 µK in the ground-only run. Doubling the integration resolution from 256 to 512 points changed the work estimates by less than 0.001%. Excited-only and the equal same-sign and opposite-sign cases had no numerically robust stable equilibrium in the central search region, so no effective depth was assigned. The excited-state shifts created a beam-dependent scattering force, while the opposite-sign case restored along x near the origin and remained anti-restoring in y and z. None of the four runs showed site localization over the final 100 ms.

## Earlier 1D diagnosis

**The 556 nm molasses cools the cloud. The current 1000 nm configuration produces too little restoring force for appreciable site localization on the simulated timescale.** The stationary mean force has stable zeros away from the origin, but their effective barriers are substantially smaller than even the already shallow fixed-state optical wells.

### Configuration and measured cooling

The experiment tracks only `x` and `vₓ` for neutral ¹⁷¹Yb. The two counterpropagating 556 nm beams are spatially uniform in this model, each at 0.05 W/m² and detuned by −500 kHz from the `F = 1/2 → F′ = 3/2` resonance. The incoherent rate model tracks both ground magnetic sublevels and all four sublevels in the selected excited hyperfine manifold. It includes Doppler and differential Stark shifts in the transition rates, magnetic-sublevel pumping, stimulated and spontaneous emission, discrete photon recoil, and the state-dependent conservative force. Gravity along `x` is zero for these runs.

The 1000 nm pair is focused at the origin. Its beam axes straddle `z` in the `x–z` plane, with the wavevector difference along `x`. The simulation samples the 3D Gaussian intensities along the atomic path and includes Rayleigh spreading. The combined waist intensity is 5 × 10⁴ W/m², the transverse intensity standard deviation is 5 mm, and the `1/e²` waist radius is 10 mm. The model uses the plane-wave phase difference for interference, so the optical spin projected onto the fixed `x` quantization axis scales with `sin(θb)`. The run uses an illustrative ground-state vector polarizability of 10⁵ atomic units (1.6488 × 10⁻³⁶ C² m²/J) and zero scalar, tensor, and excited-state vector coefficients. The 1000 nm light contributes a conservative potential and shifts the 556 nm transitions. Auxiliary scattering is disabled.

Both configurations used 20 atoms, seed 42, 10⁶ steps of 10⁻⁵ s, and samples every 100 steps. Signed initial velocities were drawn from a Gaussian with a target RMS speed of 0.25 m/s. The sampled RMS speed was 0.198 m/s and the initial axial temperature was 795.7 µK. Temperature is `m Var(vₓ)/kB`, evaluated about the sample mean. Both runs retained 100% of atoms inside the ±1 m observation interval. This metric measures escape from the simulation window. It does not measure capture by a well. The quoted final temperatures are single-seed, finite-time measurements from a small cloud. They remain above the 556 nm Doppler limit of approximately 4.4 µK. [Narrow-line ytterbium cooling measurement](https://arxiv.org/abs/1509.03233)

### Force and confinement

| Diagnostic | Baseline, 0.01° half-angle | Wider angle, 10 mrad half-angle |
|---|---:|---:|
| Grating period | 2.865 mm | 50.0 µm |
| Final axial temperature after 10 s | 16.1 µK | 12.2 µK |
| Nearest conservative ground-state well positions | ±0.710 mm | ±12.50 µm |
| Lower optical barrier at the nearest fixed-state well, divided by `kB` | ≈0.00019 µK | ≈0.011 µK |
| Magnitude of stationary net force at those wells | 2.42 × 10⁻³³ N | 1.40 × 10⁻³¹ N |
| Nearest stable stationary net-force zeros | ±1.432 mm | ±12.75 µm |
| Restoring coefficient at those zeros | ≈5.2 × 10⁻³⁰ N/m | ≈5.55 × 10⁻²⁵ N/m |
| Damping coefficient at those zeros | ≈1.11 × 10⁻²³ kg/s | ≈1.11 × 10⁻²³ kg/s |
| Estimated overdamped return time, `β/κ` | ≈2.2 × 10⁶ s | ≈20 s |
| Lower stationary mean-force barrier, divided by `kB` | ≈1.5 × 10⁻⁷ µK | ≈1.2 × 10⁻⁶ µK |

Near the waist, the fixed-state well depth is approximately `ΔU/kB ≈ αv I₀ |sin(θb)| / (2c ε₀ kB)`. The Gaussian envelope reduces the outer barriers. The two ground sublevels have opposite vector potentials, so pumping can switch an atom into a state with displaced wells. The horizontal position guides and phase-space dots mark those fixed-state minima within the 1% optical-overlap region (about ±15.2 mm). The stationary net force was nonzero at all 22 baseline and 1,214 wider-angle marked wells. At the nearest marked wells, it pointed away from the origin. The origin has a negative restoring coefficient `κ = −∂F/∂x` in both cases. Positive damping `β = −∂F/∂vₓ` explains the velocity cooling.

The net-force diagnostic uses local stationary populations at fixed position and velocity, with both recoil forces and conservative forces included. Stable zeros were bracketed by positive-to-negative crossings of `F(x, 0)`. Halving the spatial differencing step preserved the restoring sign at the nearest stable zeros. The barrier in the last row is the negative integral of `F(x, 0)` from the stable zero to the neighboring unstable zero on the shallower side. This is a static mean-force work scale. It does not measure escape in the full stochastic process. The model neglects spin precession, optical coherences, and transverse motion. Given the imposed fixed axis and the very small longitudinal spin projection, the assumed axis and experimental polarization geometry matter to any interpretation.

### Reproducing the diagnosis

From the workspace root, run `julia OOT/OOTExperiments.jl` for the current 3D versions of the 10 s cases and append `--plot` for the projected figures. Run `julia OOT/PhysicsTests.jl` to validate the motion and optical calculations. To inspect the axial force at an on-axis conservative well in the wider-angle configuration, use:

```julia
include("OOT/OOTExperiments.jl")
config = oot_configurations().wider_angle
period = 2π / abs(config.grating_wavevector)
wells = OOT.potential_minima(config, 2, -period, period)
x_well = argmin(abs, wells)
local_force_coefficients(config; x=x_well, dx=period/1000)
```

The separate crossing-angle viewer uses four beams and shows conservative potentials in a plane. At its default 180° full crossing angle, it describes a different beam geometry from the small-angle trajectory runs. Site residence times and occupancy across seeds remain unmeasured.

## Polarizability convention

`Polarizability.jl` returns dynamic scalar, vector, and tensor coefficients in C² m²/J. It uses a Wigner–Eckart reduced dipole matrix element `D` in C·m. The numerical linewidth convention is `Γ = 2π Δν_FWHM` for a natural line with population decay rate `Γ` in s⁻¹. The partial Einstein A for an individual decay branch, rather than the upper level's total linewidth, sets its dipole strength.

- The original fine-structure squared matrix element was `3π ε₀ ħ c³ A (2J′+1)/[(2J+1)ω₀³]`. The standard squared matrix element is `3π ε₀ ħ c³ A (2J′+1)/ω₀³`.
- The original hyperfine step multiplied the reduced matrix element by `√[(2J+1)(2F′+1)]` times a 6j symbol and phase. The standard factor is `(−1)^(J′+I+F+1) √[(2F+1)(2F′+1)] {J′ F′ I; F J 1}`. The old fine and hyperfine factors together effectively divided the standard squared matrix element by `2F+1`, which was absorbed into the old scalar sum.
- With the standard dipole normalization, the corrected scalar sum uses `|D|²/[3ħ(2F+1)] × [1/(ω₀−ω)+1/(ω₀+ω)]`. The transition frequency `ω₀` is signed, with the hyperfine shifts converted from Hz exactly once. The previous sum only included upward lines. Downward E1 lines contribute to all allowed ranks in the corrected sum.
- The old vector sum used `ω₀/(ω₀²−ω²)` and a rank-1 6j prefactor. The corrected sum is odd in laser frequency. It evaluates the difference between the rotating and counter-rotating terms, `1/(ω₀−ω)−1/(ω₀+ω)`. The coefficients are reconstructed from explicit 3j dipole strengths for a stretched hyperfine state. This gives zero vector coefficient at zero frequency, including for hyperfine-mediated effects.
- The tensor sum uses the even denominator. Its normalization is the stretched-state π-light polarizability minus the scalar coefficient. The tensor coefficient vanishes for `F < 1`, and the vector coefficient vanishes for `F = 0`. A state with `J = 0` and nonzero `F` still retains the hyperfine-resolved vector sum.
- For polarization proportional to `x + i y`, the absorption operator drives `Δm = +1` and the optical spin defined as `i(ε* × ε)` points along `−z`. Taking the difference of the two circular stretched-state polarizabilities then gives the coefficient normalized to `mF/(2F)`. For π light, the tensor normalization in a stretched state is unity. The tests also reconstruct the diagonal energy directly with arbitrary magnetic sublevels, all three spherical polarization components, and separate rotating and counter-rotating matrix elements.

The dipole derivation and equivalent-field convention can be compared with the general dynamic polarizability treatment. [Le Kien, Schneeweiss, and Rauschenbeutel](https://arxiv.org/abs/1211.2673)

## Optical fields, energy, and gradients

| Quantity | Previous calculation | Corrected calculation |
|---|---|---|
| Meaning of `Beam.intensity` and `light_shift` | W/cm² and a factor `10⁴/h`, producing Hz despite the rad/s documentation | W/m² and energy divided by `ħ` to return rad/s |
| Energy scale | Different intensity factors across the module and viewers | `E₀² = 2I/(c ε₀)` and `U = −I α_eff/(2c ε₀)` |
| Vector factor in `α_eff` | Viewer-specific projected amplitude | `αv (mF/2F) ξ·b` |
| Tensor factor in `α_eff` | Parametric angle applied to coefficients with inconsistent normalization | `αt [3mF²−F(F+1)]/[F(2F−1)] × [3|ε·b|²−1]/2` |
| Equivalent field | Viewer omitted `c ε₀` and used a positive sign. Grating scripts used their own prefactors. | `B_fict = −αv I ξ/(4c ε₀ μB gF F)`, equating the signed vector energy to the Zeeman energy |
| Hyperfine Landé factor | Viewer used an electronic projection alone and reused its value | Electronic and signed nuclear projections per hyperfine manifold, with the measured clock-state differential correction for ¹⁷¹Yb |
| Gaussian beam | Constant-width envelope and an ambiguous width-to-power conversion | `I = [2P/(πw²)] exp(−2r⊥²/w²)`, with `w = w₀√[1+(z/zR)²]` and `zR = πw₀²/λ` |
| Field and gradient display | Mixed position units in numerical derivatives and sampled too coarsely for the grating | Compute in T and T/m, display using `B_G = 10⁴ B_T` and `(dB/dx)_G/cm = 100 (dB/dx)_T/m` |

The shared `GaussianBeam` accepts independent power, waist, waist center, wavelength, propagation direction, and complex transverse polarization. `beam_stark_energy` and `beam_fictitious_field` sum independent beams using the coefficients at each beam's own frequency. Opposite laboratory optical spins cancel the vector part at equal intensity, while the scalar contributions add. Use `coherent_observables` for fields with a known relative phase at a common frequency. It adds complex field amplitudes before computing intensity and intensity-weighted optical spin. The field visualizer uses this within each beam pair and independently sums distinct pairs.

Dimensional checks follow from `[D²/(ħω)] = C² m²/J`, `[I/(c ε₀)] = (V/m)²`, and `[μB] = J/T`. Therefore the energy is in J, its gradient in N, its energy-to-Zeeman conversion in T, and the field gradient in T/m. In the scattering model, `2Δ/Γ` and saturation are dimensionless. Multiplying an event rate by a photon momentum gives a force in N.

## Optical-optical trap

`OOT.jl` uses the resolved ¹⁷¹Yb 556 nm `F = 1/2 → F′ = 3/2` line for molasses. The separate 1000 nm beams use an illustrative real vector polarizability of 10⁵ atomic units (`1.64877727436e-36` SI) by default. Set `tabulated_auxiliary=true` for the truncated tabulated E1 model, or supply the scalar, vector and tensor coefficients for the two manifolds. Scalar, vector, and tensor optical energies use the same convention as the viewer.

- The previous event probability summed unshifted rates and applied its helicity-dependent Zeeman term only to beam selection. The corrected model uses `Δi = 2π(νi−ν₀)−ki vi−(Ue−Ug)/ħ` for both event selection and rates. The photon momentum is `ħki`. The auxiliary signed spin projection comes from the crossing angle, with contrast `sin(θb)` for the chosen orthogonal s/p geometry projected along the fixed quantization axis.
- Ground and excited magnetic substates now participate in Clebsch–Gordan-weighted absorption, stimulated emission, and spontaneous emission. The spontaneous decay branches sum to unity for each modeled excited state. Spontaneous recoil samples the full π or σ dipole pattern. Radiation pressure is the mean of the discrete kicks, and there is no additional radiation-pressure kick.
- The old saturated Lorentzian was applied separately to each beam before a separate excited-state dwell time. The corrected stimulated rate is `W = Γ s/[2(1+(2Δ/Γ)²)]` in each direction, where `s` includes the line strength. The populations provide saturation and saturation broadening. For a single closed transition, the stationary spontaneous rate reduces to `ΓW/(Γ+2W) = (Γ/2)s/[1+s+(2Δ/Γ)²]`.
- The conservative force is `−∇U_state`, plus the optional `m g_x`. The fictitious-field Zeeman representation is an equivalent description and adds no second potential. The near-resonant 556 nm coupling enters as transitions, with no 556 nm perturbative self-shift.
- `auxiliary_peak_scattering` adds an independent elastic recoil process with a local rate scaled by the auxiliary intensity envelope. It defaults to zero because the toy real polarizability specifies no linewidth, oscillator strength, or scattering measurement. Tabulated real Stark coefficients likewise do not supply a full auxiliary scattering or Raman model.

The simulator assumes incoherent molasses, adiabatic elimination of optical coherences, and a fixed quantization axis. A secular description requires the axis to remain well defined compared with transverse Stark terms and spin-changing dynamics. This code does not propagate spin precession, coherent dark states, off-diagonal tensor couplings, or auxiliary spin-changing scattering. Those effects would require more experimental inputs and a multilevel coherent model. The solver freezes rates and forces over each event interval up to the chosen time step. The auxiliary beams cross at their common waist at the origin. The simulation evaluates each 3D Gaussian profile using the transverse distance to the corresponding beam axis and its Rayleigh expansion. The interference phase retains the plane-wave approximation near the waist. Phase-space well markers default to the region where the overlap is at least 1% of its peak. The optical force continues to decay smoothly through the Gaussian tails. The separate four-beam crossing-angle viewer neglects diffraction over its plotted near-waist region.

## Atomic data and viewer

`Atom.jl` verifies the allowed hyperfine values for ¹S₀, ³P₀, ³P₁, and ³P₂. It uses a common set of manifold center energies so transition-frequency cycles close. Updated anchors include the measured 556 and 399 nm lines, clock frequency, corrected 1389 nm spectroscopy, and clock-referenced 649 nm data. Hyperfine coefficients are separated from the center energies. Pure fine-structure E1 rules exclude the nominally forbidden ¹S₀→³P₀ and ¹S₀→³P₂ entries from E1 sums. The former can be driven by hyperfine mixing in real ¹⁷¹Yb. The truncated model does not include that induced E1 matrix element. Recorded partial A values determine the internally normalized branching probabilities. Several weak decay rates, excited-state data and the ³P₂, ³D₂ and ³D₃ center anchors are inherited estimates and have not been independently calibrated. A closed sum of recorded branches does not establish completeness of the line list. [556 nm measurement](https://arxiv.org/abs/2303.08421) · [399 nm spectroscopy](https://journals.aps.org/pra/abstract/10.1103/PhysRevA.72.032506) · [BIPM clock frequency](https://www.bipm.org/documents/20126/288516347/171Yb_518THz_2025/73007ecc-49f5-4d1d-d8ee-6793a4748598) · [1389 nm erratum](https://journals.aps.org/pra/pdf/10.1103/PhysRevA.109.039902) · [649 and 770 nm measurements](https://www.sciencedirect.com/science/article/pii/S2211379723002322) · [Clock Zeeman coefficients](https://cpb.iphy.ac.cn/en/article/doi/10.1088/1674-1056/aca14e)

The polarizability viewer uses actual substates from the atomic table. It plots SI coefficients, samples around the hyperfine resonances and masks the perturbative result within the linewidth cutoff. Its scattering curves use magnetic-sublevel dipole weights and total recorded upper-state decay rates. They are independent-line estimates for the two selected channels, with no coherent interference between intermediate states. The ratio plot shows equivalent field divided by the individual scattering rate in G·s. A ratio across a masked polarizability point is undefined.

## Numerical comparison and validation

| Quantity | Previous | Corrected |
|---|---:|---:|
| ¹⁷¹Yb ¹S₀ static scalar polarizability (C² m²/J) | 1.6945493 × 10⁻³⁹ | 1.6945441 × 10⁻³⁹ |
| ¹⁷¹Yb ¹S₀ static vector polarizability (C² m²/J) | −1.4380 × 10⁻⁴⁶ | 0 |
| ¹⁷¹Yb ³P₁, F=1/2 scalar polarizability at 1500 nm (C² m²/J) | 4.82476 × 10⁻³⁸ | 4.82335 × 10⁻³⁸ |
| ¹⁷¹Yb ³P₁, F=1/2 vector polarizability at 1500 nm (C² m²/J) | +3.68403 × 10⁻³⁸ | −7.36144 × 10⁻³⁸ |
| Crossing-angle viewer harmonic frequency at 10 mrad (Hz) | 136.98 | 230.38 |

The harmonic-frequency comparison records the earlier 399 nm visualizer and includes its change in Gaussian waist and grating spin. The current viewer uses the OOT Stark coefficients with two independent, mutually orthogonal 1000 nm gratings in the x–y plane. Each grating comes from a coherent s/p pair. The slider shows the full angle between wavevectors in each pair, with four counterpropagating beams along ±x and ±y at 180°. The plotted energy uses a fixed in-plane bisector quantization axis. Interference between distinct pairs is omitted. The displayed well frequency describes axial curvature in the selected internal state. The separate trajectory simulation uses three 1000 nm pairs and a fixed x quantization axis.

For the separate OOT model, `local_force_coefficients` computes the mean force using local stationary internal-state populations, then differentiates about `x = v = 0`. In the following historical benchmark, the detuning was −500 kHz and the illustrative 1000 nm pair used `5e-36` SI for the ground-state vector polarizability. The force at the origin was numerically zero by symmetry.

| OOT case | κ (N/m) | β (kg/s) |
|---|---:|---:|
| Baseline, signed half-angle −0.01° | −1.66 × 10⁻²⁹ | +1.11 × 10⁻²³ |
| Wider angle, half-angle 10 mrad | −5.16 × 10⁻²⁴ | +1.13 × 10⁻²³ |

Both cases damp small velocities. Both have negative local restoring coefficients, so neither gives a locally stable trap at the origin in this model. Halving both finite-difference steps preserved the signs. Retention over a finite simulation interval does not determine stability.

The table above records the original two 1 s auxiliary-beam benchmarks. The current 10 s runs and force diagnostics are documented at the top of this report. Run `julia CrossingAngleVisualizer.jl` from the OOT directory for the adjustable potential map, with optional `--tabulated` to use the tabulated Stark coefficients and `--static` to save the comparison figure.

Validation passed 82 physics checks and 198 output checks across the two 1 s runs. The polarizability, scattering, field, field gradient, and crossing-angle figures rendered. The crossing-angle slider updated the frequency marker, and a finite-difference curvature check matched the plotted frequency.

In the molasses check, the initial axial velocities are Gaussian with zero population mean and 0.25 m/s standard deviation. Temperature uses the velocity variance about the sample mean, `T = m ⟨(v_x − ⟨v_x⟩)²⟩ / k_B`. With 256 atoms and seed 42, the molasses reduced the measured temperature from 1186.18 to 49.52 μK. The no-light control stayed at 1186.18 μK. Both runs retained every atom within the 1 m observation region.

## Files

- `OpticalPhysics.jl` defines the shared constants, polarization, Stark and Zeeman factors, Gaussian intensity and gradient, grating wavevector, and unit conversions.
- `Atom.jl` updates the spectroscopy and the E1 transition graph.
- `Polarizability.jl` implements the reduced elements, hyperfine sums, light shifts, and independent beam helpers.
- `PolarizabilityExploration.jl`, `BFieldVisualizer.jl`, and `CrossingAngleVisualizer.jl` use shared optical conventions and preserve their respective plot types.
- `OOT.jl` implements the multilevel rate simulation, 3D conservative motion and recoil, and on-axis force diagnostics. `OOTExperiments.jl` reports the diagnostics.
- `PhysicsTests.jl` tests matrix-element normalization, polarization reversal and cancellation, the tune-out limit, Gaussian and optical-force gradients, SI conversions, branching, and trap-force diagnostics.
