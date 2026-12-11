# MolassesCapture.jl and the noise modules (OOTTechnicalNoise.jl, OOTNoiseStudy.jl, OOTPathNoise.jl): physics review

## MolassesCapture.jl

**Verdict:** A correct standard 3D Doppler model.

* Per-beam rate Γ/2·s/(1 + Σs + 4(δ ∓ kv)²/Γ²), with the total saturation of all six beams in the denominator.
* Mean kick ħk(R₊ − R₋).
* Diffusion: absorption plus spontaneous emission with ⟨u_x²⟩ = 1/3. Uses Poisson sampling, or a Gaussian for many events.
* Gravity is added in the half-step position update.

Approximations, all low severity:
* No magnetic or Stark shifts and no level structure (pure two-level).
* The mass is 171 u instead of 170.936 u.
* Γ/2π = 182 kHz, against 183 kHz elsewhere.

## OOTTechnicalNoise.jl

* `FourierNoise`: each mode has amplitude rms·√(2pᵢ) with a random phase, so its variance is rms²·pᵢ, as intended.
* `noise_trace`: a one-sided PSD with bin amplitude √(S·Δf) and a final RMS renormalization. The periodogram scaling (2Δt/N, and Δt/N at Nyquist) is correct.
* `relative_phase`: Φ → Φ − 2π∫Δν dt follows from E₂/E₁ ∝ e^{−i(ω₂−ω₁)t} with Δν = ν₁ − ν₂. Consistent with `pair_spin`.

## OOTNoiseStudy.jl

* `perturbed_beam` uses the Rodrigues minimal rotation k̂→k̂′, e + a×e + a×(a×e)/(1 + k̂·k̂′), which is correct, followed by Jones mixing and renormalization.
* Cooling Jones vectors are built in the cooling frame and converted once in `LocalPumping`, so the frames are consistent.
* Auxiliary frequency noise linearizes α(ν) around each carrier. This is valid because the excursions are ≪ 58 GHz.
* The pivot phase and the 0.2 m delay-line conversion are applied consistently.

## OOTPathNoise.jl

These are instantaneous force equilibria computed with the **effective** cooling model, so OOTPhysics.md issue P2 applies (unit Δm, no scalar or tensor shift). The stiffness ratios are qualitative.

No errors found in these modules.
