# OOTTransverse.jl and OOTCombined.jl: physics review

**Scope:** Per-pair Stark Hamiltonians (scalar + vector + tensor) for the angled pairs, the displaced circular tones, the cooling helicity choice, and the operating-point defaults.

**Verdict:** The Hamiltonians are exactly correct. The combined geometry's default operating point is wrong (blue-detuned and unstable).

## Hamiltonian: verified to machine precision

For each manifold F, the code uses (in ħ units):

H = −α_s I/(2cε₀) + α_v i(A*×A)·F/(4cε₀F) − (3α_T/(2cε₀F(2F−1))) Σ Q_ij{F_iF_j}

For F = 3/2 the tensor prefactor 3/(F(2F−1)) = 1, which is why `transverse_hamiltonians` can use the scalar `scale` for the tensor term.

**Independent test ([checks/brute.jl](checks/brute.jl)).** I built H directly from second-order perturbation theory over the explicit hyperfine intermediate states:

H_ab = −¼ Σ_n [⟨a|d·ℰ*|n⟩⟨n|d·ℰ|b⟩/ħ(ω_n−ω) + ⟨a|d·ℰ|n⟩⟨n|d·ℰ*|b⟩/ħ(ω_n+ω)]

The matrix elements come from Wigner–Eckart, using a random complex polarization. The result agrees with the code's formula to a **relative error of 2×10⁻¹⁶** for both ³P₁ F=3/2 and ¹S₀ F=1/2. This confirms the vector sign relative to the e^{−iωt} phase convention, the factor 1/(4cε₀F), and the tensor normalization.

## Other checks

* **Coherence model.**
  * The two beams within a pair are coherent (same frequency), which is correct.
  * The pairs are offset by 80/100/120 MHz, so their cross terms average out. The beat frequency (≥ 20 MHz) is far above the light shifts (≲ 0.7 MHz) and above Γ. The residual FM index is ~0.01.
  * The pair-specific wavelength is used for each polarizability. Correct.
* **Frame handling.** Spin vectors and Q are rotated into the grating-frame spin basis (proper rotation). The cooling Jones vectors, dipole basis and background field use the same frame, so the frames are consistent.
* **Helicity rule in `transverse_lasers`.** With S = α_v·spin and g = û·∇S·û, the forward beam gets h = sign(g). I re-derived that this is restoring for red detuning: at x > 0 the backward beam is pulled toward resonance. Confirmed numerically: at the transverse default the position Jacobian is diag(−1.14, −0.49, −0.49)×10⁻¹⁷ N/m, the damping is positive, and max Re λ = −2.2×10³ s⁻¹.
* **Displaced tones.**
  * Peak intensity 2P/(Nπw²) is correct.
  * For circular light, Q = I/6 − k̂k̂ᵀ/2, which is correct.
  * The vector term +h α_v I(k̂·F)/(4cε₀Fħ) is consistent with the Jones vector actually used, (û − ih v̂)/√2, since i(A*×A) = +hIk̂.
  * **However, the comment on line 52 said "E ∝ u + i h v", which is the opposite helicity.** (Fixed.) Also, `helicity = +1` therefore means σ⁻ about k̂. This is a documentation problem only, but it is a trap when comparing with `OOTDisplacedVisualizer`, which uses (û + ih v̂) and helicities (1,1,1) by default.

## Issues

### T1. The combined-geometry default detuning is stale: blue-detuned and anti-trapping. Severity: high (any run that relies on the defaults)
Calling `initialize_oot(geometry=:combined)` gives 51.5 mW angled power (100 µm waist), 412 mW displaced power and a −3248.2 kHz bare detuning. At the origin the dressed ³P₁ levels sit at −3602/−3437 kHz, a mean differential shift of −3519.5 kHz. The light is therefore **+271 kHz blue of the dressed centre**. Measured with [checks/trapcheck2.jl](checks/trapcheck2.jl):

| Configuration | δ_eff | Jacobian diagonal (N/m) | Damping (kg/s) | max Re λ |
|---|---|---|---|---|
| Default (412 mW displaced) | **+271 kHz** | **+1.45, +1.72, +1.72 ×10⁻¹⁷** | **−5.8, −10, −10 ×10⁻²²** | **+9.7×10³ s⁻¹** |
| 206 mW displaced | −130 kHz | −8.1, −2.7, −2.7 ×10⁻¹⁷ | +3.0, +2.0, +2.0 ×10⁻²¹ | −3.5×10³ s⁻¹ |
| Archived study point (2 mW angled, 120 µm, −930 kHz) | −54 kHz | −2.0, −1.3, −1.3 ×10⁻¹⁸ | +2.7×10⁻²¹ | −5.2×10² s⁻¹ |

The −3248.2 kHz value was calibrated at 206 mW displaced power (`results/combined_trajectories/verify.jl`). The displaced default was later raised to 412 mW without recalibrating. The archived `combined_*`, `gravity_frontier` and `continuous_combined` studies all pass an explicit detuning and are **not affected**.

**Fix:** Either derive the default detuning from the computed dressed-centre shift (for example δ = shift − 200 kHz, as the transverse comment intends), or restore 206 mW.

### T2. The combined-geometry helicities are hard-coded as (+,−,−). Severity: low. **Fixed**: now derived by `gradient_helicity_lasers`, which gives (+,−,−) at every archived point
They happen to be restoring at the checked points. Unlike `transverse_lasers`, they are not derived from the gradient sign, so a change of displaced helicity, power ratio or waist can silently make an axis anti-restoring.

**Fix:** Reuse the gradient rule from `transverse_lasers`.

### T3. The 5 MHz tone spacing is only marginally "incoherent". Severity: low. **Mitigated**: the tones now sit at ±20/3 MHz, giving a 6.67 MHz minimum beat
At the combined default, the light shifts are ~3.5 MHz, comparable to the 5 MHz displaced–angled beat. The co-propagating displaced tone and angled pair of the same family interfere at 5 MHz with a modulation amplitude of ~0.3–0.5 MHz. That gives FM index β ~ 0.1 on the 556 nm transition and a ~1 % sideband weight, which is consistent with neglecting it, but only barely.

**Recommendation:** Keep beat frequencies ≥ 5× the largest light shift, or check one point with the Floquet or time-dependent Hamiltonian.

## References
Full entries are in [README.md](README.md#references): [1] Le Kien et al. 2013, [2] Sullivan et al. 2026 (shift-beam coherence).
