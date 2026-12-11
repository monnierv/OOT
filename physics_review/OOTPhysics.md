# OOTPhysics.jl: physics review

**Scope:** Beam geometry, pair interference and the photon-spin density, Gaussian beams, the vector-Stark "fictitious field", the polarization quadrupole, and the effective (analytic) cooling force with its Jacobians. This file is the basis of the visualizers and of the `:longitudinal` geometry. The `:transverse` and `:combined` simulations use only its geometry and `pair_spin`/`polarization_quadrupole`.

**Verdict:** The field optics are correct. The effective cooling model is a coarse approximation, and the mirrored (longitudinal) geometry has a coherence error.

## Verified

* **Pair field and spin.** E = √I₁ ê₁ + √I₂ e^{−iΦ} ê₂, with Φ = k(k̂₁ − k̂₂)·r + φ, is correct for Re(ℰe^{−iωt}). Then i(E*×E)/2 = √(I₁I₂) sinΦ (ê₁×ê₂), as `pair_spin` returns.
  * The analytic gradients include the Gaussian log-derivatives. I re-derived ∂ ln I/∂z = (2ρ²/w² − 1)·2z/(z_R²(1+z²/z_R²)) and ∂ ln I/∂ρ = −4ρ/w².
  * Intensity I₁ + I₂ + 2√(I₁I₂)(ê₁·ê₂)cosΦ is correct. All default pairs use orthogonal s/p polarizations, so they have no scalar fringe (by design).
* **Transversality.** Every polarization is ⊥ to its k̂ for `BeamPair`, `MirroredBeamPair` and `NormalBeamPair`.
* **Rotation.** `TRANSVERSE_Q` is orthogonal with det = +1. Cross products, and therefore spin pseudovectors, transform covariantly.
* **Fictitious field and energy.** E = α_v m_F i(A*×A)·n̂/(4cε₀F) and B = E/(g_F μ_B m_F). This is Le Kien's vector Hamiltonian, with A in intensity units (|A|² = I). The normalization differs from Sullivan et al. Eq. (1), i(E×E*)α^V/(4g_Fμ_BF), only by the field-amplitude and sign conventions. Here α_v is defined consistently in `PolarizabilityExplorer` (σ⁺ − σ⁻ of the stretched state).
* **Polarization quadrupole.** Re(A_i*A_j) − δ_ij|A|²/3 is correct.
* **Gouy phase and wavefront curvature.** Both are omitted. This is justified: z_R ≈ 85 mm at w = 200 µm, so the differential Gouy phase over 100 µm is ~2×10⁻⁵ rad.
* **Saturation algebra.** s/(1+4δ²/Γ²), rate = Γ/2·s_eff/(1+Σs_eff), and the analytic position and velocity Jacobians (quotient rule, envelope log-gradient) are all correct. I_sat = πhcΓ/(3λ³) = 1.39 W/m².
* **MOT helicity logic.** The forward detuning is δ − kv − h·shift and the backward detuning is δ + kv + h·shift. That means both beams of a pair have the same helicity about their own propagation direction (standard MOT).

## Issues

### P1. The mirrored ("longitudinal") geometry treats coherent beams as incoherent. Severity: high (for `:longitudinal` results only)
`mirrored_pairs` builds, for each grating, two copies with propagation ±b̂, and the x, y and z gratings all at **the same wavelength**. `evaluate` and `polarization_quadrupole` sum their spins and quadrupoles incoherently.

* Within one grating, the intended spins cancel along b̂. The ±b̂ copies give √(I₁I₂) sinΦ(c b̂ − s â) and √(I₁I₂) sinΦ(−c b̂ − s â), which sum to −2 sinθ √(I₁I₂) sinΦ â. The designed field is therefore suppressed by **2 sinθ ≈ 0.02**.
* The cross-copy interference that the incoherent sum discards is not suppressed. Counter-propagating copies produce a λ/2 ≈ 0.74 µm lattice in spin and intensity, with amplitude ~√(I₁I₂). That is roughly 50× the retained longitudinal field.

Unless the experiment frequency-offsets every copy (as the transverse geometry does with `PAIR_OFFSETS_HZ`), the longitudinal results do not represent the real field.

**Fix:** Either give each copy and each grating a distinct frequency offset ≫ Γ and ≫ the light shifts, documenting it as a requirement, or sum all same-frequency beams coherently.

### P2. The effective cooling model uses a unit Δm projection. Severity: moderate (visualizers, `OOTWavelengthStudy`, `OOTPathNoise`, legacy `trap_step`)
`cooling_response` shifts each beam by h·g_F′μ_B(B·d̂)/ħ, which is a vector shift of one unit of m′. For ¹S₀(F=1/2) → ³P₁(F′=3/2):

* σ⁺ drives |½,½⟩→|3/2,3/2⟩, whose shift is 3/2 units, with CG² = 1.
* It also drives |−½,½⟩→|3/2,½⟩, with ½ unit and CG² = 1/3.

For pumped atoms, the effective model **underestimates the trapping detuning slope by ≈1.5×**. Further approximations:
* B_⊥ is ignored (no π or σ∓ redistribution).
* No scalar or tensor shift enters the detuning. At the transverse point the scalar shift alone is −679 kHz at the centre, varies ≈45 kHz across a cell, and has a conservative gradient force.
* There is no optical pumping.

Spring constants, equilibria and stability maps from these tools are therefore qualitative. The full model (`OOTLocalPumping.jl`) does not have these limitations.

**Fix:** Label these figures as effective-model, or compute them with `dressed_stationary`/`local_force_coefficients`.

### P3. The ground manifold is hard-coded with α_v = 0 in the legacy path. Severity: negligible
This is justified, since the hyperfine-induced ground-state α_v is ~10⁻⁷ a.u.

### P4. Fixed-axis energy in `manifold_observables`. Severity: low (legacy)
The `:ground`/`:excited` conservative force uses m_F·(spin·n̂) about a fixed axis. That is valid only with a bias field ≫ the fictitious field. The transverse path diagonalizes the full Hamiltonian instead.

## References
Full entries are in [README.md](README.md#references): [1] Le Kien et al. 2013, [2] Sullivan et al. 2026.
