# OOT.jl: physics review

**Scope:** Configuration and defaults, the legacy effective scattering stepper (`trap_step`), the legacy tensor spectrum, gravity, the integrator, the initial conditions and the escape criteria. The local-pumping core is reviewed in `OOTLocalPumping_OpticalPumping.md`.

## Verified

* **Resonance and I_sat.** The resonance is the ³P₁ F′=3/2 hyperfine level (+A/2 above the centroid). I_sat = πhcΓ/(3λ³) = 1.39 W/m², the stretched two-level value, consistent with CG = 1 for the cycling transition.
* **Integrator.** Velocity Verlet, with the trapezoidal momentum update for the conservative and gravity forces. Exact for constant gravity.
* **Gravity.** m·g. The scalar input points along the grating-1 axis; a tuple is taken in the cooling frame. `vertical_cooling_imbalance` conserves the pair's total power (I·w²).
* **Initial state.** Maxwell–Boltzmann momenta σ_p = √(mk_BT), rotation-invariant. Ground states start in an unpolarized mixture of lab-basis states. Loading is uniform in a sphere (cube-root radius).
* **`trap_step` thinning.** Each beam's actual rate is ≤ Γ/2·s/(1+s), so the Poisson thinning is exact. Recoil is +ħk on absorption plus an isotropic h/λ kick.
* **`tensor_hamiltonian`.** The prefactor −3α_T/(2cε₀ħF(2F−1)) is Le Kien's, and is verified in OOTTransverse_OOTCombined.md.
* **Temperature estimate.** m·Var(v)/k_B per axis, about the mean.

## Issues

### O1. The combined-geometry default detuning is stale and blue. Severity: high
See OOTTransverse_OOTCombined.md, issue T1. Line 285 sets −3248.2 kHz and line 296 sets 412 mW. Together they give an anti-trapping, heating default (max Re λ = +9.7×10³ s⁻¹).

### O2. The legacy tensor spectrum uses inconsistent vector and tensor weights. Severity: none in practice. It is reachable only without local pumping, and no archived result uses it.
`tensor_spectrum` diagonalizes H_T + (gF μ_B B_axis/ħ)/F · F_axis. Dividing by F makes the stretched level reproduce the "unit Δm" effective shift. The physical vector Hamiltonian is g_F μ_B B·F/ħ, so the vector part is scaled by 1/F = 2/3 while the tensor part keeps full strength. The tensor-to-vector ratio, and therefore the predicted tensor-induced redistribution, is inflated by 1.5×. Further simplifications:
* Only the beam-axis component of B is used.
* Only absorption into the "stretched" state is weighted, ignoring the CG = 1/3 transitions.

**Fix:** Retire this path in favour of the local model, or use the full vector field with unit scaling.

### O3. The effective scattering detuning uses a unit Δm projection. Severity: moderate (legacy)
See OOTPhysics.md, issue P2. The docstring acknowledges it ("effective unit magnetic projection per helicity").

### O4. The escape criteria define "loss" geometrically. Severity: analysis choice, not physics
For transverse runs, an atom counts as escaped once any grating-frame coordinate exceeds the smallest auxiliary waist (200 µm), even though it might return. Retention fractions therefore depend on this cutoff. `combined` disables it by default; keep that in mind when comparing retention across geometries.

### O5. A zero background magnetic field is the default. Severity: assumption
The excited-state splittings that do the trapping are ~10–170 kHz near the centre. g_F′μ_B = 1.39 MHz/G, so stray fields of 10 mG produce shifts of order 14 kHz. Real-field nulling to the few-mG level is therefore an implicit requirement of all zero-field results. The `background_field` option exists for this; the noise study sweeps it.

## References
Full entries are in [README.md](README.md#references): [1] Le Kien et al. 2013.
