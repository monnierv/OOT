# PolarizabilityExplorer.jl: physics review

**Scope:** Hyperfine-resolved scalar, vector and tensor dynamic polarizabilities (`hyperfine_dipole2`, `vector_model`, `polarizability_model`, `polarizabilities`).

**Verdict:** Correct. The prefactors, signs and phase conventions agree with Le Kien, Schneeweiss & Rauschenbeutel, EPJD 67, 92 (2013) [arXiv:1211.2673]. The code's own π-polarization cross-check also passes.

## Independent derivation

Reduced dipole elements in the Racah convention:

* |⟨J_u‖d‖J_l⟩|² = 3πε₀ħc³(2J_u+1)A/ω³
* |⟨F‖d‖F′⟩|² = (2F+1)(2F′+1){J F I; F′ J′ 1}²|⟨J‖d‖J′⟩|²

`hyperfine_dipole2` matches both. Its 6j symbol {j_l j_u 1; f_u f_l I} is the same symbol after a column permutation.

With E(t) = Re(ℰ e^{−iωt}) and U = −¼|ℰ|²α = −Iα/(2cε₀):

* α_s = Σ_{F′} |d|²/(3(2F+1)) · 2ω_{F′F}/(ħ(ω²_{F′F} − ω²)). This is odd in the signed transition frequency, so lower states enter negatively. Matches `even_response`.
* α_v = α(σ⁺) − α(σ⁻) for m = F, which is Le Kien's convention, where α(σ±, m=F) = α_s ± α_v/2 + …. The difference of the absorptive and counter-rotating denominators is 2ω/(ħ(ω_n² − ω²)), which is even in ω_n. The sign of a lower-state contribution therefore enters through Δm = −q. The code does exactly this.
* α_T = (−1)^{F+F′} √(10F(2F−1)/(3(F+1)(2F+1)(2F+3))) {1 1 2; F F F′} |d|² · 2ω_n/(ħ(ω_n² − ω²)). This matches Le Kien Eqs. (16)–(18).

## Numerical checks ([checks/pol.jl](checks/pol.jl))

| λ | α_s(³P₁ F=3/2) | α_v | α_T | α_s(¹S₀) | α_v(¹S₀) |
|---|---|---|---|---|---|
| 1479.734 nm | 1.766×10⁵ | 2.635×10⁵ | −1.70×10⁴ | 111 | 2×10⁻⁷ |
| 1000 nm | −18.7 | −182 | 31 | 123 | −8×10⁻⁶ |

Values are in atomic units (1 a.u. = 1.6488×10⁻⁴¹ C m²/V).

* A direct m-resolved π sum reproduces α_s ± α_T for m = 3/2 and m = 1/2 to machine precision.
* The explicit-intermediate-state brute-force test in [checks/brute.jl](checks/brute.jl) (see `OOTTransverse.md`) independently confirms the vector sign and the tensor normalization.
* Sign sanity check: just red of an F→F+1 resonance, σ⁺ on m = F couples more strongly than σ⁻, so α_v > 0, as computed.

## Approximations

1. **Real part only, no linewidth.** Valid here (Δ ≈ 58 GHz ≫ Γ_D ≈ 2×10⁶ s⁻¹). The 100 MHz exclusion window is irrelevant at the operating point.
2. **Truncated level list.** No core or high-n states are included. The error on α_s(³P₁) is negligible at 1480 nm because the resonance dominates. The ground-state α_s comes out ~20 % low (harmless).
3. **Single-resonance sensitivity.** See Atom.md, issue A1. Any study that tunes λ within ±1 nm of 1479.3 nm inherits the uncertainty of the ³D₂ line data.

No errors found.

## References
Full entries are in [README.md](README.md#references): [1] Le Kien et al. 2013.
