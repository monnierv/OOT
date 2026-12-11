# OOTAuxiliaryLoss.jl and OOTRepumping.jl: physics review

**Scope:** Off-resonant scattering of the 1479.7 nm auxiliary light from ³P₁ through (6s5d)³D₂, shelving into ³P₂, the Kramers–Heisenberg photon energy, and the 496.8 nm ³P₂→(6s6d)³D₂ repumper.

**Verdict:** The rate expressions and angular factors are correct. The issues are approximations and inconsistent input data.

## Verified

* **Scattering rate operator.** Γ_D Ω²/(Γ_D² + 4Δ²), with Ω² = 2|⟨d·A⟩|²/(cε₀ħ²), A in intensity units, and D_q = (−1)^{F′−m′}(F′ 1 F; −m′ q m)⟨F′‖d‖F⟩. Correct, with the same Racah-convention reduced elements as the polarizability.
* **Size estimate.** For transverse defaults: Γ_D ≈ 2.0×10⁶ s⁻¹, Δ ≈ 2π·58 GHz and U/ħ ≈ 2π·0.68 MHz. That gives a scattering rate of ≈ 24 s⁻¹ while the atom is in ³P₁. Multiplied by the excited fraction and the 12 % ³P₂ branch, the shelving rate is ~0.1–0.3 s⁻¹. This is a relevant loss on 250 ms runs, and it is modelled.
* **Outgoing photon energy.** ω_out = ω_in + (E_i − E_f), computed with consistent centroids and hyperfine offsets.
* **Repumper.** Absorption rate Ω²/Γ/(1+4δ²/Γ²), LS-coupling strengths that sum to 1 over the lower levels, Gaussian beam with Rayleigh range, and a Doppler term. All correct.
* **³P₁ F=½ dark interval.** Decay at Γ, with a hyperfine-resolved branch to the ground state.

## Issues

### X1. Hyperfine scattering paths are added incoherently. Severity: low
The Raman amplitudes through ³D₂ F′=3/2 and F′=5/2 into the same final state should interfere. At Δ = 58 GHz versus a 3.3 GHz hyperfine splitting, the interference term is of order a few % of the rate and of the final-state branching.

### X2. Incoming recoil is taken along the pair bisector. Severity: negligible
The direction error is θ = 10 mrad.

### X3. ³D₂ data uncertainty propagates linearly into the loss rate. Severity: moderate
The loss rate is proportional to A(³D₂) × branching / Δ². See Atom.md, issue A1.

### X4. The repumper's upper-level width is inconsistent with Atom.jl. Severity: low. **Fixed**: `REPUMP_LINEWIDTH` is now derived from Atom.jl, giving 3.95×10⁷ s⁻¹ and τ = 25.3 ns, against the reported 24.2(12) ns
`REPUMP_LINEWIDTH = 8.47×10⁷ s⁻¹`, split by LS factors with ω³ weights, implies an A(6s6d ³D₂→³P₁) that disagrees with the 3.13×10⁷ s⁻¹ recorded in Atom.jl, which comes from Tang et al. Decays to (6s6p)¹P₁ and 6s7p are set to zero (`other_branching = 0`). Both affect the repump efficiency and the residual loss.

**Fix:** Use one source for both files, and include an `other_branching` estimate.

### X5. Repump recoil frame. Severity: none
The emission direction is rotated only for `:transverse`, not for `:combined`. This is harmless because the emission is isotropic.

## References
Full entries are in [README.md](README.md#references): [4] Yamaguchi thesis, [5] Opt. Commun. 1981 (6s6d lifetime), [8] Tang et al.
