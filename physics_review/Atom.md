# Atom.jl: physics review

**Scope:** ¹⁷¹Yb manifolds, hyperfine energies, line frequencies, partial Einstein A coefficients, E1 selection rules and mass. The Rb-87 data was not reviewed because no OOT path uses it.

**Verdict:** The data structures are correct. One input matters much more than the others: the (6s5d)³D₂ entries now set the auxiliary-light polarizability, and their provenance is weak.

## Verified

| Item | Check | Result |
|---|---|---|
| Hyperfine energy (Casimir) | E = A·K/2 with K = F(F+1) − I(I+1) − J(J+1). B = 0 for I = 1/2. | Correct. ³P₁ F=3/2 lies +A/2 = +1978.9 MHz above the centroid, and F=1/2 lies −A. Splitting 1.5A = 5937 MHz (lit. 5.94 GHz). |
| ³P₁ A = 3957.833 MHz, g_J = 1.4928 | Literature | OK. g_F(F′=3/2) = g_J·5/7.5 = 0.995 matches `DEFAULT_EXCITED`. |
| ¹S₀ g_F = −5.36×10⁻⁴ | −μ/(Iμ_B) with μ = +0.4919 μ_N | OK, including the sign. |
| ¹S₀–³P₁ Γ = 1.1498×10⁶ s⁻¹ | τ = 870 ns, Γ/2π = 183 kHz | OK. |
| E1 rules (`e1_allowed`, ΔF, Δm) | Parity, \|ΔJ\| ≤ 1, no 0→0 | OK. The 578 and 507 nm lines are correctly excluded from E1 sums. |
| ³D₁ branching | A ratios 3P₀ : 3P₁ : 3P₂ ≈ 64 : 35 : 1 | Matches the commonly used theory values. |
| Mass | 170.9363302 u | OK. |

## Issues

### A1. ³D₂ (6s5d) anchor and rates control the trap strength. Severity: moderate (data uncertainty)
At the operating wavelength of 1479.734 nm, the auxiliary light is only **≈ 58 GHz red of ³P₁(F=3/2) → ³D₂(F′=5/2)** at 1479.308 nm. The ³P₁ excited-state polarizability is dominated by this one line: α_s ≈ 1.77×10⁵ a.u. and α_v ≈ 2.63×10⁵ a.u. (see `PolarizabilityExplorer.md`). As a result:

* α ∝ A(³D₂→³P₁) / Δ, so every relative error in A and in Δ passes straight into the light shifts, the fictitious-field gradient and the −882 kHz detuning calibration.
* The ³D₂ centroid is marked in the source as a *"legacy anchor pending calibrated replacement"*. It equals the NIST ¹⁷⁴Yb term difference (6759.94 cm⁻¹). The ¹⁷¹Yb isotope shift of this line and the ±0.01 cm⁻¹ (≈300 MHz) tabulation uncertainty together give an uncertainty of order 0.5–1 % on Δ.
* The recorded partial rates (³P₁: 1.759×10⁶ s⁻¹, ³P₂: 2.45×10⁵ s⁻¹) imply τ(³D₂) = 499 ns and a ³P₂ branch of 12.2 %. The literature found so far (Yamaguchi, Kyoto PhD thesis, citing the measurement) gives τ ≈ 460 ns and ≈10 % to ³P₂. That would put A(³D₂→³P₁) at ≈1.96×10⁶ s⁻¹, about 11 % above the recorded value. This has not been changed, because it rescales every polarizability and calibrated detuning. Check these rates against a measured ³D₂ lifetime and branching ratio, or against the CI+MBPT values of Porsev et al. (arXiv:physics/9903004).
* The ³D₂ hyperfine constant, A = 1315 MHz, is scaled from ¹⁷³Yb. A ~10 % error moves the F′=5/2 component by ~0.3 GHz, which is 0.5 % of Δ.

**Recommendation:** Measure, or take from the literature, the absolute ¹⁷¹Yb ³P₁(F=3/2)→³D₂(F′=5/2) frequency, and pin A(³D₂→³P₁) to a measured lifetime and branching ratio. Then quote the trap parameters with an uncertainty band of about ±10 % on α_v.

### A2. 6s6d partial A values are theory estimates. Severity: low
These values come from Tang et al. CI+MBPT. They contribute little at 1480 nm. The repumper model (`OOTRepumping.jl`) uses a different total width for the 6s6d ³D₂ level (8.47×10⁷ s⁻¹, LS-split) from the 3.13×10⁷ s⁻¹ partial rate recorded here, so the two files were mutually inconsistent. **Fixed**: the repumper now derives its width from this partial rate.

### A3. Missing levels. Severity: low
The ground-state polarizability includes only ³P₁ and ¹P₁. That gives α_s(¹S₀, 1480 nm) ≈ 111 a.u., about 20–25 % below full calculations. The effect on the simulation is negligible, because the ground-state light shift is only ~0.4 kHz.

## References
Full entries are in [README.md](README.md#references): [3] Porsev et al., [4] Yamaguchi thesis, [6] Bowers et al. 1996, [7] NIST ASD, [8] Tang et al.
