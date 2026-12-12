# ¹⁷¹Yb ³P₁ auxiliary transitions at 1032 nm (→ 5d6s ¹D₂) and 680 nm (→ 6s7s ³S₁)

This is a spectroscopic assessment only: no atomic trajectory simulations were run. All rates are **per atom in ³P₁(F=3/2)**. For a per-atom rate during cooling, multiply by the ³P₁ occupation. That occupation is about 0.19 in the 1479.734 nm runs: the conditional rate of 23.5 s⁻¹ there corresponds to the 4.4 s⁻¹ seen in the simulation.

## Verdict

**¹D₂ (1032 nm, red side) justifies OOT simulations; ³S₁ (680 nm) does not.**

- **Same sign pattern as 1479.734 nm.** On the red side of ¹D₂, αv > 0, Δαs > 0 and αT < 0, with |αv/αT| ≈ 13–17 (15.5 at 1479.734 nm). The existing operating logic, including the sign of the cooling detuning, carries over directly.
- **The tensor problem seen at 1538.977 nm is absent.** That point has |αv/αT| = 3.3, and its tensor shift caused anti-damping in the earlier runs.
- **Large gain over the default at 1 W and above.** At the 1479.734 nm gradient (51.5 mW, 200 µm, 10 mrad):

  | Power | Scattering | Dark (³P₂) leak | Remainder dark (upper bound) |
  |---|---|---|---|
  | ≤1 W (−21 GHz) | 7× lower | 4.3× lower | 1.5× lower |
  | ≤10 W (−173 GHz) | 46× lower | 26× lower | 10× lower |

  The blue side at 10 W is better still (97× and 50×), but every sign is reversed relative to the current configuration.
- **Shifts stay comparable to the default.** At fixed gradient, the differential scalar shift is about 0.67× and the tensor shift 0.65–0.8×. A ±50 kHz error in the auxiliary frequency changes αv by less than 3×10⁻³ (|∂lnαv/∂ν| ≤ 0.05 GHz⁻¹ at ≥20 GHz detuning).
- **Cost.** Watts of 1032 nm light instead of 51.5 mW, and a non-negligible ¹S₀ light shift at these powers:

  | Power | ¹S₀ shift (attractive) | Equivalent |
  |---|---|---|
  | 1 W | 12 kHz | 0.6 µK |
  | 10 W | 119 kHz | 5.7 µK |

  At 10 W the ground-state potential is comparable to the cooled temperature (≈6 µK), so it must be included in any simulation at that power.
- **Main uncertainty: the dark fraction of ¹D₂.** About 20 % goes to ³P₂, which a ³P₂ repumper recovers. Up to a further 36 % of the width is not assigned to a measured channel; see the [consistency notes](#consistency-notes).

**³S₁ (680 nm).**
- At equal power its gradient per scattering is about 3× worse than ¹D₂, and its gradient per dark leak about 10× worse. At 1 W it is 2.2× better than the reference in scattering but 0.43× worse in dark leak.
- 64 % of scattered photons end in ³P₀ or ³P₂, which would need both repumpers.
- |αv/αT| ≈ 3. This is the tensor-dominated regime that failed at 1538.977 nm.
- It does not reach the reference gradient below about 0.1 W, and is only competitive in scattering above about 5 W of 680 nm light.

## Files

| File | Content |
|---|---|
| `model.jl` | Extended atom, parameters with uncertainties, polarizabilities (PolarizabilityExplorer, i.e. the OOT Hamiltonian convention), independent sum, scattering and leakage, figures of merit |
| `verify.jl` | Independent hyperfine-resolved sum vs PolarizabilityExplorer, and the full second-order Stark Hamiltonian vs the code's scalar + vector + tensor Hamiltonian (random complex polarization, ¹S₀ and ³P₁, 12 wavelengths). Worst relative difference 3×10⁻¹⁴ |
| `benchmark.jl` → `benchmark_fit.txt`, `benchmark.csv` | ¹⁷⁴Yb magic-wavelength benchmark and fit of ⟨³P₁‖d‖¹D₂⟩ |
| `scans.jl` → `scan_*.csv`, `fig_*.png`, `zero_crossings.txt` | Scans of 1000–1100, 650–710, 1030–1037 and 679–681 nm (adaptive grid refined geometrically from 100 MHz off each hyperfine resonance) |
| `comparison.jl` → `fixed_gradient_table.md/.csv` | Fixed-gradient comparison for power limits of 0.1–50 W, and the summary table with Monte-Carlo errors |

Run from the repository root, e.g. `julia results/aux_transitions_1032_680/scans.jl`. Runtimes are under about 1 min each. `Atom.jl` and the simulation's default `YB171` are not modified: `model.jl` builds its own atom.

## Atomic data

Reduced matrix elements are |⟨J‖d‖J′⟩| in e·a₀, Racah convention, with |⟨J_u‖d‖J_l⟩|² = 3πε₀ħc³(2J_u+1)A/ω³.

| Quantity | Adopted (1σ) | Source / note |
|---|---|---|
| ⟨³P₁‖d‖¹D₂⟩ | **0.424(28)** | Fit to the ¹⁷⁴Yb magic wavelengths (this work). Porsev 1999 theory: 0.54(10) |
| ⟨³P₂‖d‖¹D₂⟩ | 0.38(8) | Porsev 1999, Table I |
| ⟨¹P₁‖d‖¹D₂⟩ | not used; implied 2.72 | Set by the lifetime remainder. Porsev theory: 3.60(70) |
| τ(¹D₂) | 6.7(5) µs | Bowers et al. 1996 (measured) |
| ¹⁷¹Yb ¹D₂ A_hfs | −1.573(8) GHz | JOSA B 9, 332 (1992) |
| ¹D₂ energy | 27677.665 cm⁻¹ | NIST ASD (even isotope; ¹⁷¹Yb isotope shift neglected, GHz scale) |
| ³S₁ branching (³P₀, ³P₁, ³P₂, ¹P₁) | 0.130, 0.360, 0.508, 0.002 | ω³-scaled Porsev matrix elements 1.98(10), 3.53(15), 5.05(20), 0.73(15). Agrees with Kroeze et al. 2025: 0.130(13), 0.360(25), 0.508(26), 0.0021(9) |
| τ(³S₁) | 13.8(17) ns | Kroeze et al. 2025 (weighted mean of measurements) |
| ³S₁ A_hfs | 6838.69 MHz | Atom.jl (unchanged) |
| 6s7s ¹S₀: ⟨³P₁‖d‖⟩, ⟨¹P₁‖d‖⟩, τ | 0.22(2), 4.31(80), 45.8(1.0) ns | Porsev 1999 Table I/II. Only a background term here (611 nm) |
| Static α(¹S₀) | 141(6) a.u. | Dzuba & Flambaum 2010 |
| Static α₀(³P₁) | **268(23)** a.u. | Fit (this work). Porsev: 278(15) |
| Static α₂(³P₁) | 23.6(4) a.u. | Weighted mean of three Stark measurements quoted by Porsev 1999 |
| ¹P₁ → ³D₁,₂ leak | 10⁻⁷ | Order of magnitude only; Honda et al. 1999 value not confirmed |

Every other line is taken unchanged from `Atom.jl`: the ³D₁ and ³D₂ lines used at 1479/1539 nm, ¹S₀–¹P₁ and ³P₁, the 6s6d levels, and the rest. States missing from the sum (core, Rydberg series, 6s7p, 6p², …) enter as frequency-independent remainders. These are fixed so that the static limits equal the three static targets above (ground +38 a.u.; ³P₁ scalar +70 a.u., tensor −10 a.u. at nominal). There is no vector remainder. At 1479.734 nm the extended atom gives αs, αv, αT = 1.7667×10⁵, 2.6348×10⁵, −1.7008×10⁴ a.u., against 1.7661×10⁵, 2.6348×10⁵, −1.6999×10⁴ for the simulation's default model.

### Consistency notes

1. **Porsev's ⟨³P₁‖d‖¹D₂⟩ = 0.54 is inconsistent with the measured magic wavelengths.**
   - It predicts 1037.98 nm (π) and 1038.86 nm (σ). The measured values are 1035.68(4) and 1036.12(3) nm.
   - Propagating all priors gives a prior spread of only ±2.3 nm, so the measurement constrains the matrix element tightly.
   - Fitting (⟨³P₁‖d‖¹D₂⟩, α₀) to the two magic wavelengths gives 0.4235 ± 0.0085 (from the magic-λ errors). Repeating the fit for 200 draws of all other parameters adds ± 0.027.
   - The fit is consistent with Zheng et al.'s statement that the theory places the line about 6 nm off (1026.36 vs 1032.45 nm), i.e. the theoretical ¹D₂ wavefunction is not accurate.
2. **¹D₂ lifetime budget.**
   - With the fitted value, A(→³P₁) = 6.6×10⁴ s⁻¹ (44 % of 1/τ) and A(→³P₂) = 3.0×10⁴ s⁻¹ (20 %).
   - The remaining 5.3×10⁴ s⁻¹ (36 %) is assigned to ¹P₁. That corresponds to ⟨¹P₁‖d‖¹D₂⟩ = 2.7, compatible with Porsev's 3.6(7). With Porsev's 0.54 instead, the implied value is only 1.3, which is a second sign that 0.54 is too large.
   - The remainder could also include decay to the odd-parity 4f¹³5d6s² J=2 level at 23189 cm⁻¹, which Porsev does not treat. Its downstream fate is unknown.
   - The tables therefore give a **"remainder dark" upper bound** in which this 36 % is counted as permanent loss.
3. **³S₁.** The Porsev matrix elements with ω³ scaling reproduce the Kroeze 2025 branching to within 0.1 %. Atom.jl's ³S₁ (τ ≈ 15.9 ns, pure-LS branching 0.15/0.40/0.45) is replaced here by the measured lifetime and this branching.
4. **Partial vs total rates.**
   - Every line uses a partial A, both for the matrix element and for the polarizability.
   - The width of each upper level is the sum of its partial rates, and that sum equals the measured 1/τ for ¹D₂ and ³S₁.
   - Decay destinations are weighted by the partial rates.
   - ¹P₁ cascades return to ¹S₀ except for the 10⁻⁷ leak.

## Methods

- **Polarizabilities** are hyperfine-resolved second-order sums. They use `PolarizabilityExplorer.polarizability_model` and `vector_model` on the extended atom: Le Kien convention, U = −Iα/(2cε₀), αv = α(σ⁺) − α(σ⁻) of the stretched m = +F state, and stretched π giving αs + αT. These are the same conventions and operators as the OOT Hamiltonian.
- **Checks (`verify.jl`).**
  - An independent sum written from scratch, with its own 6j recoupling, gives α_q(m) from which s, v and t are formed. It agrees to 10⁻¹⁴.
  - A brute-force matrix −¼Σ_n[(d·ℰ*)|n⟩⟨n|(d·ℰ)/(ħ(ω_n−ω)) + (d·ℰ)|n⟩⟨n|(d·ℰ*)/(ħ(ω_n+ω))], for random complex ℰ, equals the code's scalar + vector (spin-vector) + tensor (quadrupole) Hamiltonian to 10⁻¹⁵ for ¹S₀ F=1/2 and ³P₁ F=3/2. This verifies the vector expression and the tensor sign independently.
- **Scattering out of ³P₁(F=3/2).**
  - Weak excitation, with an incoherent Lorentzian per resolved upper hyperfine level F′, the same model as `OOTAuxiliaryLoss.jl`: W = (2/(cε₀ħ²))·Γ/(Γ²+4Δ²)·D_q†D_q per unit intensity.
  - The "unpolarized average" is Tr ΣW_q/12, i.e. averaged over 3 polarizations and 4 sublevels.
  - The range is the minimum and maximum eigenvalue over pure σ⁺/σ⁻/π.
  - For ³S₁ the minimum is close to zero, because m = +3/2 driven by σ⁺ has no F′ = 5/2 partner and is dark.
  - Only the dark branches (³P₀, ³P₂, other) count as loss. Decay back to ³P₁ or ¹S₀ continues cooling.
  - Coherent interference between F′ levels is neglected. This matters only within a few GHz of the lines.
- **Gradient proxy.** The central fictitious-field gradient is ∝ αv·I·q with q = 2k sinθ, so at fixed waist and crossing angle it is ∝ |αv|·I/λ. The required power for the 1479.734 nm gradient is P = 51.5 mW·(|αv|/λ)_ref/(|αv|/λ). αT is reported separately and not folded into the proxy: it multiplies a different operator, has no linear gradient at the cell centre, and shifts the lines across the cell. Intensity is the total central value I = 2P/(πw²) (w = 200 µm), which reproduces the 678 kHz Δαs shift at 51.5 mW. Shifts are |α|I/(2cε₀h).
- **Masking.** A point is flagged as perturbatively unreliable if any of the following holds at the required power:
  - it lies within 100 MHz of a resonance;
  - Σ Ω²/4Δ² exceeds 1 % for any upper level;
  - the ³P₁ light shift exceeds 10 % of the detuning.

  Flagged points are shaded orange and excluded from the tables. In practice only a few hundred MHz around the resonances are flagged.
- **Uncertainties.** 200 Gaussian draws of all parameters (adopted set) are made at a fixed detuning from the nearest hyperfine resonance. Line positions are fixed by NIST energies; the ¹⁷¹Yb isotope shift of the ¹D₂ line is unknown at the GHz level, so measure the line before relying on detunings below about 20 GHz. The required power is uncertain by about 14 % at 1 W and 17 % at 10 W, the dark leak by about 40 % (from ⟨³P₂‖d‖¹D₂⟩ = 0.38(8)), and the remainder-dark bound adds a factor of up to 2.8.

## Results

### Resonances, zero crossings and magic wavelengths (`zero_crossings.txt`)

| Region | Feature | λ (nm) |
|---|---|---|
| ¹D₂ | Resonances F′=3/2, F′=5/2 | 1032.4530, 1032.4670 |
| ¹D₂ | αv = 0 | 1032.4519 (0.4 GHz blue of F′=3/2, from the hyperfine cancellation), 1036.1244 (¹D₂ term cancels the negative background ≈ −200 a.u. from ³D₁,₂, ³S₁ and 6s6d) |
| ¹D₂ | αT = 0 | 1032.4420, 1034.8354 |
| ¹D₂ | ³P₁ scalar tune-outs | 1019.236, 1032.454, 1087.073 |
| ¹D₂ | ¹⁷¹Yb F=3/2 scalar magic | 1035.950 |
| ³S₁ | Resonances F′=3/2, F′=1/2 | 680.1454, 680.1612 |
| ³S₁ | αv = 0, αT = 0, scalar tune-out / magic | 680.1559, 680.1665, 680.1586 (all between the hyperfine components) |

- **Blue side of ¹D₂.** For the stretched F=3/2 state, the F′=3/2 vector term opposes the F′=5/2 term. Blue of both lines they partly cancel, so |αv| peaks at about 2.8×10⁴ a.u. at +2 GHz, and the minimum required power on the blue side is 0.34 W (0.1 W is not reachable). On the red side αv grows without such a limit: 0.1 W at −2.2 GHz.
- **Far from both lines.** The background αv ≈ −200 a.u. needs about 45–50 W.

### ¹⁷⁴Yb benchmark (J = 1, π light parallel to B)

| | Δm=0: α₀ − 2α₂ | \|Δm\|=1: α₀ + α₂ |
|---|---|---|
| Measured (Zheng 2020, θp = 0) | 1035.68(4) | 1036.12(3) |
| Porsev 0.54 | 1037.98 | 1038.86 |
| Prior Monte Carlo | 1038.1 ± 2.3 | 1039.1 ± 2.8 |
| Fit (0.4235, α₀ = 268) | 1035.68 | 1036.12 (χ² ≈ 0) |

`benchmark.csv` lists both magic wavelengths against ⟨³P₁‖d‖¹D₂⟩.

### Summary at the 1479.734 nm gradient

Per ³P₁ atom; median ± σ over 200 parameter draws (from `fixed_gradient_table.md`):

| Point | λ (nm) | P (W) | Scatter (s⁻¹) | Dark leak (s⁻¹) | Dark, remainder dark | Gradient/scatter ÷ ref | Gradient/dark ÷ ref | Δαs shift (kHz) | αT shift (kHz) | ¹S₀ shift (kHz) | \|αv/αT\| |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 1479.734 (default) | 1479.734 | 0.0515 | 23.5 | 2.87 (³P₂) | 2.87 | 1 | 1 | +678 | −65 | 0.6 | 15.5 |
| 1538.977 (³D₁ blue) | 1538.977 | 0.0535 | 83.9 | 54.4 (³P₀) | 54.4 | 0.28 | 0.053 | −676 | −318 | 0.6 | 3.3 |
| ¹D₂ red ≤0.1 W | 1032.4748 | 0.10 ± 0.014 | 28.8 ± 2.2 | 5.5 ± 2.2 | 15.6 | 0.84 | 0.52 | +419 | −68 | 1.2 | 10.4 |
| ¹D₂ red ≤1 W | 1032.5403 | 1.01 ± 0.14 | 3.43 ± 0.27 | 0.65 ± 0.27 | 1.86 | 7.0 | 4.3 | +457 | −52 | 12 | 13.6 |
| ¹D₂ red ≤10 W | 1033.0821 | 10.2 ± 1.7 | 0.53 ± 0.04 | 0.11 ± 0.04 | 0.29 | 46 | 26 | +466 | −42 | 119 | 16.6 |
| ¹D₂ blue ≤1 W | 1032.3930 | 1.01 ± 0.13 | 3.64 ± 0.28 | 0.69 ± 0.28 | 1.97 | 6.6 | 4.1 | −491 | +40 | 12 | 17.8 |
| ¹D₂ blue ≤10 W | 1031.5433 | 10.2 ± 1.1 | 0.25 ± 0.02 | 0.058 ± 0.017 | 0.14 | 97 | 50 | −473 | +52 | 119 | 13.5 |
| ³S₁ red ≤1 W | 683.4607 | 1.01 ± 0.15 | 10.4 ± 1.5 | 6.6 ± 1.0 | 6.7 | 2.2 | 0.43 | +301 | +154 | 15 | 3.0 |
| ³S₁ blue ≤1 W | 676.8676 | 1.01 ± 0.15 | 10.4 ± 1.5 | 6.6 ± 0.9 | 6.7 | 2.2 | 0.43 | −320 | −156 | 15 | 3.0 |

- **Dark leak by line.** ³P₂ dominates for ¹D₂; ³P₀ is ≤ 3 % of the leak at ≤10 W and comes from background lines. For ³S₁ the leak is 21 % ³P₀ and 79 % ³P₂.
- **Frequency sensitivity, (1/αv)∂αv/∂ν:**

  | Point | GHz⁻¹ |
  |---|---|
  | 1479.734 nm | 0.017 |
  | ¹D₂ ≤1 W | 0.05 |
  | ¹D₂ ≤10 W | ≤0.007 |
  | ¹D₂ ≤0.1 W | 0.47 |

  At ≤0.1 W a 50 kHz frequency error changes αv by only 2×10⁻⁵, but the ¹D₂ position and the isotope shift must be known to well below 1 GHz.

The full power-limit table (0.1, 0.5, 1, 5, 10, 20, 50 W, each side of each line) is in `fixed_gradient_table.md`. Each row gives the farthest detuning, in the stretch contiguous with the line, that reaches the gradient within the power limit. Rows marked "scan edge" reached the end of the 70 nm search window, so the limit was not binding. The ¹D₂-blue 50 W row (962 nm) and the ³S₁ 20–50 W rows are dominated by background lines rather than the named transition.

### Figures

Each figure (`fig_broad_1000_1100.png`, `fig_fine_1030_1037.png`, `fig_broad_650_710.png`, `fig_fine_679_681.png`) has nine panels. Polarizability axes are signed-log, with resonances, tune-outs and zero crossings marked:
1. ³P₁ αs, αv, αT;
2. ¹S₀ αs;
3. Δαs;
4. |αv/αT| and |αv/Δαs|;
5. per-intermediate αv contributions;
6. (1/αv)∂αv/∂ν;
7. scattering and leakage per unit intensity, with the sublevel/polarization range;
8. figures of merit normalized to 1479.734 nm: αv per scattering, gradient per scattering, and gradient per dark leak (including the remainder-dark bound);
9. required power and the Δαs, αT and ¹S₀ shifts at fixed gradient.

## Suggested next step (not done)

Run the noiseless transverse OOT at the ¹D₂ red ≤1 W point (1032.540 nm, about 1.0 W). Use the existing auxiliary-loss model with a ¹D₂ band and the ³P₂ repumper. Repeat at about 10 W with the ¹S₀ optical potential included. First measure the ¹⁷¹Yb ¹D₂ line position.

## References

- S. G. Porsev, Yu. G. Rakhlina, M. G. Kozlov, PRA 60, 2781 (1999): E1 amplitudes (Table I), lifetimes (II), static polarizabilities (III).
- K. Kroeze, M. Kristensen, S. Pucher, "¹⁷¹Yb reference data", arXiv:2509.04416 (2025): ³S₁ lifetime and branching, ³D₁ branching.
- C. J. Bowers et al., PRA 53, 3103 (1996): ¹D₂ lifetime 6.7(5) µs.
- Z. Zheng et al., PRA 102, 062805 (2020) (arXiv:2011.06759): ¹⁷⁴Yb ¹S₀–³P₁ magic wavelengths near 1036 nm.
- V. A. Dzuba, V. V. Flambaum, arXiv:0908.2278 (2010): static α(¹S₀) = 141(6) a.u.
- JOSA B 9, 332 (1992): ¹⁷¹Yb ¹D₂ hyperfine constant.
- F. Le Kien, P. Schneeweiss, A. Rauschenbeutel, EPJ D 67, 92 (2013) (arXiv:1211.2673): scalar/vector/tensor convention.
- NIST Atomic Spectra Database (level energies).
- K. Honda et al., PRA 59, R934 (1999): ¹P₁ → ³D leak (order of magnitude; value not confirmed here).
