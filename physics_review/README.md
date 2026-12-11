# Independent physics review of the ¹⁷¹Yb OOT simulation

The review was done on 2026-12-11 at commit 397177a plus the working tree. The detailed review of each file is in the linked documents below. The reproducible numerical checks are in [checks/](checks/); run each one with `julia physics_review/checks/<name>.jl`.

A first pass made no code changes. A follow-up made the targeted fixes listed under [Changes made](#changes-made). `PhysicsTests.jl` passes (154 tests, no failures) after those changes.

## Bottom line

The core physics of the production model (the `:transverse` and `:combined` geometries with local optical pumping) is **correct**:

* **Stark Hamiltonian:** the scalar, vector and tensor terms, including the sign of the vector term relative to the e^{−iωt} field convention, agree with a brute-force second-order perturbation calculation over explicit hyperfine intermediate states to a relative error of 2×10⁻¹⁶.
* **Polarizabilities** follow Le Kien et al. [1] exactly.
* **Dipole matrices** are proper rank-1 tensor operators, with phases consistent with the spin matrices.
* **The rate model** reproduces two-level saturation exactly when stimulated emission is enabled.
* **Recoil, gravity and the integrator** are correct.

What remains:

* The combined-geometry **default detuning** is stale. Archived studies set the detuning explicitly and are fine.
* The absorption-as-jump model is a **heuristic** near the trap centre.
* The design is **sensitive to the (6s5d)³D₂ line data**.

## Key physical fact
At 1479.734 nm, the auxiliary light is **≈ 58 GHz red of ³P₁(F=3/2) → (6s5d)³D₂(F′=5/2)** at 1479.31 nm. The ³P₁ response is dominated by this one line:

* α_s ≈ 1.77×10⁵ a.u., α_v ≈ 2.63×10⁵ a.u., α_T ≈ −1.7×10⁴ a.u.; the ground state is only 111 a.u.
* The differential scalar shift is large: −679 kHz at the transverse centre and about −3.5 MHz at the combined default. The code handles it, and the bare detunings compensate for it.
* Trap strength, detuning calibration and ³P₂ shelving loss all scale with the ³D₂ line data.

## Archived combined operating points
Computed with [checks/archived_points.jl](checks/archived_points.jl). Throughout this section, δ_eff is the bare detuning minus the mean dressed differential shift at the origin.

| Setting (angled mW / detuning kHz / displaced mW) | δ_eff (kHz) | dB_fict/dx diagonal (G/cm) | Helicities | Stable? |
|---|---|---|---|---|
| Default: 51.5 / −3248.2 / 412 | **+271** | 388, −198, −198 | + − − | **No** (Re λ = +9.7×10³ s⁻¹) |
| verify: 51.5 / −3248.2 / 206 | −130 | 387, −198, −198 | + − − | Yes |
| d206: 0.5 / −450 / 206 | −30 | 3.7, −1.9, −1.9 | + − − | Yes |
| d309: 2 / −710 / 309 | −35 | 12.0, −6.1, −6.1 | + − − | Yes |
| d412 (combined_412_low): 2 / −930 / 412 | −54 | 12.6, −6.4, −6.4 | + − − | Yes |
| g1–g5 (gravity_frontier) | −12 to −76 | 6–43 (x) | + − − | Yes |
| previous_combined: 38.6 / −2368 / 103 | −130 | 290, −148, −148 | + − − | Yes |
| "displaced only" (continuous_combined): 0 / −400 / 206 | **+1.3** | 1.1, −0.5, −0.5 | + − − | **No** (x anti-restoring, Re λ = +1.4×10³ s⁻¹) |

* Every archived study except the displaced-only control is red-detuned and linearly stable.
* The fictitious field has a quadrupole-like (2, −1, −1) gradient, and its signs match (+, −, −) everywhere.
* The displaced-only control sits essentially on resonance with the dressed centre. If it was meant as a working control, its detuning should be about 50 kHz further red.

## Findings by severity

| # | Severity | Where | Finding | Status |
|---|---|---|---|---|
| 1 | **High** (defaults only) | `OOT.jl` lines 285 and 296 | The combined default detuning (−3248.2 kHz) was calibrated at 206 mW displaced power, but the default is now 412 mW, so the light is **+271 kHz blue** and anti-trapping. Studies that set the detuning explicitly (all archived ones) are unaffected. | **Open.** Derive the default δ from the centre shift, or revert to 206 mW. |
| 2 | Legacy, out of scope | `OOTPhysics.mirrored_pairs` | The longitudinal geometry sums coherent same-frequency beams incoherently. | Out of scope (legacy). |
| 3 | Heuristic | `cooling_response` and the visualizers | The effective model uses a unit Δm and no scalar or tensor detuning, so the trap slope is ≈1.5× low for pumped atoms. | Understood as a heuristic; the figures are qualitative. |
| 4 | None in practice | `OOT.tensor_spectrum`, `PumpModel`/`:fixed_x` | These legacy paths have inconsistent vector/tensor weights and default to no stimulated emission. | Reachable only without local pumping. Transverse and combined require local pumping, and no archived result uses these paths (only `PhysicsTests.jl` does). **No impact.** |
| 5 | Moderate | `OOTLocalPumping` ([details](OOTLocalPumping_OpticalPumping.md)) | Absorption is a real-√Lorentzian jump. The 556 nm light shift and the inter-channel phase are dropped, and the cooling beams are incoherent. This matters where dressed splittings are ~Γ, i.e. near the trap centre. | **Open.** Benchmark against a full OBE at a few (r, v) points. |
| 6 | Moderate (data) | `Atom.jl` (6s5d)³D₂ | The centroid is a "legacy anchor" taken from the ¹⁷⁴Yb NIST value [7]. The recorded rates imply τ = 499 ns and a ³P₂ branch of 12.2 %. The literature found so far gives τ ≈ 460 ns and ≈10 % [4]. That suggests A(³D₂→³P₁) is ≈ 10 % low, and α and the trap strength with it. | **Open, not changed.** Changing it rescales α_v, α_s and every calibrated detuning. Decide before changing. |
| 7 | Low | `OOTCombined.jl` helicities | The helicities were hard-coded as (+,−,−). | **Fixed:** they are now derived from the field gradient. |
| 8 | Low | `OOTCombined.jl` tone spacing | The minimum beat note was 5 MHz. | **Fixed:** now 6.67 MHz, the maximum possible without moving the angled offsets. |
| 9 | Low | Comments | "E ∝ u+ihv" was wrong, and the stimulated-emission docstring was wrong. | **Fixed.** |
| 10 | Low | Repumper width | It was 8.47×10⁷ s⁻¹ (τ = 11.8 ns), inconsistent with Atom.jl. | **Fixed:** now derived from Atom.jl, giving τ = 25.3 ns, which agrees with the reported 24.2(12) ns [5]. |
| 11 | Low | Per-step freezing of the optics | Lag anti-damping κΔt/(2β) is ≈ 4 % (transverse default) and ≈ 0.4 % (d412). | Monitor for fast or capture atoms. |
| 12 | Low | Auxiliary scattering | The hyperfine Raman paths are added incoherently. | A few % effect. |
| 13 | Assumption | Global | Zero stray magnetic field; isotropic spontaneous emission; escape defined at the auxiliary waist. | State these with the results. |

## Changes made
1. **Combined cooling helicities are derived from the field gradient.** New functions in `OOTCombined.jl`:
   * `vector_gradient_diagonal(trap)` projects ∂H_e/∂x onto F (the scalar and tensor parts drop out) and returns ûᵢ·∇S·ûᵢ in the cooling frame. It includes the angled pairs, the displaced tones and any background field.
   * `gradient_helicity_lasers` applies the `transverse_lasers` rule, which is restoring for red detuning.
   * `initialize_oot(geometry=:combined)` now uses it.
   * At every archived point this reproduces (+, −, −), so no archived configuration changes. Trajectories were not re-simulated.
2. **Displaced tone spacing.** `DISPLACED_TONE_OFFSETS_HZ` moved from ±5 MHz to ±20/3 MHz about each angled carrier. That puts all nine carriers on a uniform 6.67 MHz grid. `MIN_CARRIER_SEPARATION_HZ` is now shared with `OOTDisplacedVisualizer`. The polarizability change is ~2×10⁻⁵ relative and has no visible effect on δ_eff or the stability numbers.
   * A larger spacing requires widening `PAIR_OFFSETS_HZ`. With 30 MHz pair spacing, ±10 MHz tones would give 10 MHz beats.
3. **Comments.**
   * The displaced-tone Jones vector is documented as E ∝ u − i·helicity·v (helicity = +1 is σ⁻ about k̂), with a helicity convention note on `displaced_operators`.
   * The `initialize_oot` docstring now describes the stimulated-emission defaults and the derived helicities correctly.
4. **Repumper width.** `REPUMP_LINEWIDTH` is now A(³P₁←6s6d ³D₂) from Atom.jl (3.13×10⁷ s⁻¹), divided by the LS ³P₁ fraction (0.793), giving 3.95×10⁷ s⁻¹.
   * The ³P₁ partial rate now matches Atom.jl exactly, and the ³P₂ partial rate is 8.2×10⁶ s⁻¹.
   * The previous value of 8.47×10⁷ s⁻¹ was 2.1× too large.
   * The one archived run that used repumping, `results/transverse_without_technical_noise`, was produced with the old width. Its peak repump rate per unit intensity is unchanged (∝ A_P2/Γ), but the line is now 2.1× narrower.

## Verified items (no action needed)
* Pair interference, photon spin density and analytic gradients. Gouy phase and curvature are negligible.
* Polarization coherency, frame rotations (det = +1), Gaussian intensity and I_sat.
* The hyperfine Casimir formula, g_F values and the ¹⁷¹Yb nuclear g-factor sign.
* The transverse helicity rule and the transverse default stability (Re λ = −2.2×10³ s⁻¹, δ_eff = −203 kHz).
* The inter-pair coherence treatment of the transverse geometry (≥ 20 MHz offsets ≫ light shifts).
* The off-resonant scattering normalization and Kramers–Heisenberg energy bookkeeping.
* Repumper angular strengths; noise-synthesis normalization; the Rodrigues pointing rotation.

## References
Verification status is noted for each entry. "Not verified" means the value was seen only in a search summary or secondary source, and the primary paper was not read.

1. F. Le Kien, P. Schneeweiss, A. Rauschenbeutel, "Dynamical polarizability of atoms in arbitrary light fields: general theory and application to cesium", Eur. Phys. J. D **67**, 92 (2013), [arXiv:1211.2673](https://arxiv.org/abs/1211.2673). Source of the scalar/vector/tensor conventions; independently re-derived and checked numerically ([checks/brute.jl](checks/brute.jl)).
2. N. Sullivan, S. Jackson, B. Ha, B. Braverman, "Magneto-optical trapping of neutral atoms in a light-induced effective magnetic field", Phys. Rev. A **114**, L051101 (2026), [doi:10.1103/hb72-ym3s](https://doi.org/10.1103/hb72-ym3s) (local copy: `misc/sullivan_et_al.pdf`). OOT concept, effective-field convention and shift-beam coherence discussion.
3. S. G. Porsev, Yu. G. Rakhlina, M. G. Kozlov, "Electric-dipole amplitudes, lifetimes, and polarizabilities of the low-lying levels of atomic ytterbium", Phys. Rev. A **60**, 2781 (1999), [arXiv:physics/9903004](https://arxiv.org/pdf/physics/9903004). Recommended theory cross-check for the (6s5d)³D₂ rates. Not compared in detail here.
4. S. Yamaguchi, PhD thesis, Kyoto University, "Metastable state of ultracold and quantum degenerate ytterbium atoms", [PDF](http://yagura.scphys.kyoto-u.ac.jp/publications/thesis/PhD_yamaguchi.pdf). Quotes τ((6s5d)³D₂) ≈ 460 ns and ≈10 % branching to ³P₂, citing an earlier measurement. Not verified against the original measurement.
5. "Lifetime- and quantumbeat measurements in the excited 4f¹⁴6s6d D-states in the Yb I-spectrum using stepwise laser excitation", Opt. Commun. (1981), [ScienceDirect](https://www.sciencedirect.com/science/article/abs/pii/0030401881903941). Reported τ((6s6d)³D₂) = 24.2(12) ns. Not verified: the value comes from a search summary, and the paper was not accessible.
6. C. J. Bowers et al., "Experimental investigation of excited-state lifetimes in atomic ytterbium", Phys. Rev. A **53**, 3103 (1996), [ResearchGate](https://www.researchgate.net/publication/13376381_Experimental_investigation_of_excited-state_lifetimes_in_atomic_ytterbium). Likely primary source for the 5d6s lifetimes. Not read.
7. NIST Atomic Spectra Database, Yb I energy levels, [physics.nist.gov/asd](https://physics.nist.gov/PhysRefData/ASD/levels_form.html). Source of the ¹⁷⁴Yb term energies used as the ³D₂ anchor in `Atom.jl`.
8. Tang et al., CI+MBPT Yb reduced dipole matrix elements, J. Phys. B, [doi:10.1088/1361-6455/aac181](https://doi.org/10.1088/1361-6455/aac181). Source of the 6s6d partial A values in `Atom.jl`, as cited in the code. Not re-checked.

## Index
* [Atom.md](Atom.md)
* [PolarizabilityExplorer.md](PolarizabilityExplorer.md)
* [OOTPhysics.md](OOTPhysics.md)
* [OOTTransverse_OOTCombined.md](OOTTransverse_OOTCombined.md)
* [OOTLocalPumping_OpticalPumping.md](OOTLocalPumping_OpticalPumping.md)
* [OOT.md](OOT.md)
* [OOTAuxiliaryLoss_OOTRepumping.md](OOTAuxiliaryLoss_OOTRepumping.md)
* [MolassesCapture_Noise.md](MolassesCapture_Noise.md)
