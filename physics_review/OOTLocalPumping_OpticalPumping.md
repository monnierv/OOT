# OOTLocalPumping.jl and OpticalPumping.jl: physics review

**Scope:** The state-resolved Monte-Carlo wave-function model used by the transverse and combined geometries: dipole matrices, cooling polarization projection, dressed-state Lorentzian jump operators, spontaneous and stimulated emission, recoil, the state-dependent conservative force, the integrator, and the steady-state Lindblad solver. The legacy fixed-x `PumpModel` is also covered.

**Verdict:** The model is physically sound and carefully constructed. The remaining issues are explicit approximations of the incoherent rate picture, plus one legacy default.

## Verified

| Item | Check |
|---|---|
| CG amplitudes, F=½→F′=3/2 | 1, √(2/3), √(1/3) with Condon–Shortley signs, all positive for F′ = F+1. Σ_q D_qD_q† = 𝟙 on the excited manifold, so each excited state decays at Γ. ([checks/dip.jl](checks/dip.jl)) |
| Phase consistency, dipoles vs. spin matrices | D_q satisfies [J_z,D_q] = qD_q and [J₊,D_q] = √(2−q(q+1)) D_{q+1}, with J acting as F_e D − D F_g. Verified to 2×10⁻¹⁶. The coherences produced by the Stark Hamiltonian are therefore consistent with the absorption and emission operators. |
| Polarization projection | c_q = ê_q*·ε (Julia `dot` conjugates the first argument), and ε = (û + ih v̂)/√2 with v̂ = k̂×û is σ⁺ about k̂. Correct for E = Re(ℰe^{−iωt}). |
| Dressed detuning | δ − (E_i − G_j) with δ = ω_L − ω₀ − k·v. Correct sign. The Doppler term is refreshed after every jump. |
| Saturation | With stimulated emission, the rate model reproduces the two-level result R = Γ/2·s/(1+s+4δ²/Γ²) exactly. I checked s = 2, δ = −100 kHz: R_sim = 274131.4293 s⁻¹ against theory 274131.4293 s⁻¹, and the force ħkR agrees to 10⁻¹⁰. |
| Degeneracy | The jump operator V_e(D∘W)V_g† is independent of the eigenbasis choice in a degenerate subspace, and continuous near degeneracy. |
| MCWF waiting time and channel selection | Standard. Bisection resolves the jump time to ~0.3 ps. |
| Recoil | Absorption +ħk_L, stimulated emission −ħk_L along the beam, spontaneous emission h/λ isotropic. |
| Conservative force | F = −ħ⟨ψ|∂H/∂r|ψ⟩ for the occupied manifold (ground or excited), including the scalar term. The finite-difference chain rule between grating and cooling frames is correct. |
| Steady state | The Lindblad superoperator and trace-preserving null-space projection are correct. The force is Σ_b ħk_b(absorption − stimulated emission). |

## Approximations

### L1. Absorption is a jump into the excited state; the dispersive part of the 556 nm coupling is dropped. Severity: moderate (unquantified)
Adiabatically eliminating the optical coherence gives a complex weak-drive amplitude, ∝ (Ω/2)/(Δ + iΓ/2). The code keeps only √L, the magnitude. Two things are lost:

* **The cooling-light-induced light shift (the real part).** Per beam this is ~ sΓ²/(8δ) ≈ 13 kHz at the transverse point, with an m-dependent part for circular light. It is comparable to the ground-state optical pumping rate (~10 kHz per beam). In the balanced MOT configuration the opposite-helicity beams largely cancel it, but imbalance, Doppler shifts and Zeeman-like shifts break that cancellation.
* **The relative phase between channels with different detunings.** This matters when excited-state dressed splittings are ~Γ, which is exactly near the trap centre (tensor splitting 32–166 kHz versus Γ = 183 kHz). The excited-state coherence created by absorption therefore has the wrong phase there.

The model also treats the six 556 nm beams as mutually incoherent, although they share one frequency. That excludes polarization-gradient and lattice effects; these are weak for this narrow line (Γ ≈ 50 recoil frequencies).

**Recommendation:** Benchmark `dressed_stationary` against a full optical Bloch equation solve (1S₀ + ³P₁, all six beams, H_Stark) at a few (r, v) points near the centre. Report the force and damping discrepancy. The repo already has an OBE solver in `benchmarks/sullivan/ensemble/obe.py`.

### L2. Optics and Stark gradients are frozen per mechanical step. Severity: low at the archived settings
The detuning seen by a moving atom lags by ~(∂ω/∂x)·v·Δt/2. This acts as anti-damping of size κΔt/2 compared with β:

| Point | κΔt/(2β) |
|---|---|
| Transverse default | ≈ 4 % |
| Combined study point | ≈ 0.4 % |

**Recommendation:** For capture studies with fast atoms or larger gradients, keep κΔt/(2β) ≪ 1 and |∇ω|·v·Δt ≪ Γ, or reduce Δt.

### L3. Spontaneous emission is isotropic. Severity: low
The dipole pattern is neglected. This changes the per-axis diffusion by ≲ 20 %, with a small effect on axis temperatures.

### L4. The ³P₁ F=1/2 level is excluded from the Stark Hamiltonian. Severity: negligible
Light-shift mixing is ≲ 3.5 MHz / 5.9 GHz ≈ 6×10⁻⁴.

## Issues (legacy path)

### L5. The legacy `PumpModel` and `:fixed_x` path. Severity: moderate (legacy results only)
* **Stimulated emission is off by default outside transverse/combined.** Without stimulated emission, ρ_e = R/(Γ+R) instead of R/(Γ+2R). With six beams at s = 0.75 and δ = −120 kHz, the excited fraction is 0.45 instead of 0.31, so scattering, force and diffusion are overestimated by up to ~45 %. The asymptotic force at high s becomes ħkΓ instead of ħkΓ/2.
* **Detuning and force use B_x only.** `pumping_acceptance` and `occupied_force` project onto the fixed x axis, so they are valid only with a strong x bias field.

The transverse and combined defaults use the full local model with stimulated emission on, and are unaffected.

### L6. Documentation mismatch. Severity: trivial. **Fixed**
The `initialize_oot` docstring says stimulated emission is *"temporarily disabled in both pumping modes by default"*. The actual default is enabled for transverse and combined.
