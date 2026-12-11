# Three-pair displaced-beam restoring-force study

This study uses the separate displaced-beam model. The established angled-pair OOT remains a reference for the original orientation and cooling-beam axes. The trial calculations use stationary dressed-state scattering forces and their derivatives. Auxiliary wavelength is 1479.734 nm, total power is 51.5 mW, Gaussian waist is 200 µm, and displacement within each pair is 200 µm. The six incoherent tones keep their distinct offsets of 75, 85, 95, 105, 115, and 125 MHz. Cooling consists of the same six Cartesian 556 nm beams at 0.75 peak saturation and 5 mm waist.

## Restoring force and tuning

The original displaced geometry inherited cooling helicities of (+, −, −) for the +x, +y, +z beams, with opposite helicities on the counterpropagating beams. Its stiffness is negative along all three axes. The useful fix is to reverse all three cooling pairs to (−, +, +), leaving the auxiliary helicities unchanged. The center scalar transition shift is about −412.0 kHz. Setting the bare cooling detuning to −541.973 kHz puts the central scalar-corrected detuning near −130.0 kHz. Tensor shifts and the small residual vector shifts remain in the dressed transition frequencies and strengths.

| Configuration | Bare detuning (kHz) | Symmetric stiffness eigenvalues (10⁻¹⁸ N/m) | Symmetric damping eigenvalues (10⁻²¹ kg/s) | Largest real mechanical eigenvalue (s⁻¹) |
|---|---:|---|---|---:|
| Original optics and cooling | −882 | −0.117, −0.0545, −0.0545 | 0.186, 0.186, 0.196 | +384 |
| Original geometry, helicity corrected and retuned | −541.973 | 0.625, 0.625, 1.385 | 2.341, 2.341, 2.558 | −276 |
| Auxiliary layout rolled 60° about cooling x | −541.973 | 0.625, 0.625, 1.385 | 2.341, 2.341, 2.558 | −276 |
| Auxiliary layout rolled 30°, with bisectors tilted 20° about their original displacement axes before the roll | −541.973 | 0.592, 0.592, 1.282 | 2.356, 2.356, 2.523 | −256 |

With detuning retuned alone, the original helicities still produced negative stiffness along all three axes, with a maximum real mechanical eigenvalue of +512 s⁻¹. Reversing the helicities alone at −882 kHz gave local stability, with a maximum real eigenvalue of −327 s⁻¹. Retuning after the reversal increased the weakest stiffness by about 11.5×. [One-change controls](tuning_controls.csv)

The matrices use `K = −∂F/∂r` and `D = −∂F/∂v`. The mechanical eigenvalues are computed from the full block matrix `[0 I; −K/m −D/m]`, including the antisymmetric parts. The tilted example adds a circulating y–z coupling of about 0.373 × 10⁻¹⁸ N/m. Its symmetric stiffness ratio improves from 0.451 to 0.462, but its weakest axis is slightly softer and its local decay rate is slower. The pure roll has essentially no effect on central stiffness and damping.

The finite search tested 320 geometry and auxiliary-helicity sets, each with eight cooling helicity assignments and scalar-corrected detunings of −130, −200, and −300 kHz. The score rewarded inward radial forces on sampled shells, a strong outer restoring-force floor, positive z restoring force, and balanced principal stiffness. It penalized antisymmetric stiffness. The 60° roll had the highest sampled score but was effectively tied with the retuned original geometry. The tilted geometry offered the stronger far-out z response. At 200 µm, the weaker of its two z restoring forces was 6.77 × 10⁻²⁴ N, versus 6.18 × 10⁻²⁴ N for the retuned original, a gain of about 10%. Its central circulation is the trade-off.

At 102 directions per shell and ten shell radii from 10 to 250 µm, every sampled tilted-case direction was inward and radially damped. The retuned original had inward force at all those sampled points and positive radial damping in 100/102 directions on the 150 and 175 µm shells. These shell results are a spatial proxy. Capture from finite velocity requires a separate dynamical calculation.

## Pair contributions and the original z profile

In the original cooling-frame geometry, the displacement axes project onto z in the ratio 1:−2:1. The bisectors have z projections approximately −0.289, +0.577, and −0.289. The three large individual contributions to ∂Bx/∂z are −0.01635, +0.03271, and −0.01636 T/m. They almost cancel at the origin. Away from it, the middle beam pair samples a different displacement and a different transverse Gaussian envelope, so its contribution no longer cancels the other two. This produces the extra off-diagonal Bx lobes in the z scan. Along y the middle pair has zero displacement projection and the other two have opposite projections. Their symmetric envelope combination suppresses Bx. Along x all three displacement projections are equal and the transverse contributions largely cancel. The pair-resolved center fields and full gradient matrices are in the diagnostics file.

In the SVD plots, displacements follow the right singular vectors of the central gradient and fields are projected onto the corresponding left singular vectors. Near-degenerate singular values can rotate the associated directions substantially with small geometry changes. The Cartesian plots retain a fixed laboratory basis for comparison.

The analytic pair gradients agree with central finite differences to better than 2.4 × 10⁻⁷ relative at the derivative step used here. Halving the stiffness and damping derivative steps changed the matrices by less than 1.4 × 10⁻⁶ relative.

[Full matrices and individual pair terms](diagnostics.toml) · [Candidate rankings](ranked.csv) · [Finite-difference checks](convergence.txt)

| Plot | PNG | PDF |
|---|---|---|
| Principal field and gradient profiles | [PNG](principal_profiles.png) | [PDF](principal_profiles.pdf) |
| Individual pair contributions to Bx | [PNG](pair_contributions.png) | [PDF](pair_contributions.pdf) |
| Scattering force in xy, xz and yz | [PNG](scattering_force_maps.png) | [PDF](scattering_force_maps.pdf) |
| Sampled restoring region and z forces | [PNG](restoring_region.png) | [PDF](restoring_region.pdf) |

To regenerate from the repository root:

```sh
OPENBLAS_NUM_THREADS=1 julia --threads=12 results/displaced_stability/study.jl
OPENBLAS_NUM_THREADS=1 julia --threads=12 results/displaced_stability/export.jl > results/displaced_stability/convergence.txt
python results/displaced_stability/plot.py
```
