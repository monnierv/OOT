# Displaced-beam transverse OOT viewer

Run with `julia OOTDisplacedVisualizer.jl`. Use the controls to select the plane, manifold, and quantity, then update the comparison. Drag the 3D plot to rotate it. To export the default comparison without a display, use `julia OOTDisplacedVisualizer.jl --export`. To check the gradients and polarization convention, use `julia OOTDisplacedVisualizer.jl --check`.

The six 1479.734 nm auxiliary beams share 51.5 mW, giving 8.583 mW each. Within each pair, both beams propagate along the original bisector. They are displaced by ±d/2 along the original grating axis, with d = 200 µm and w = 200 µm by default. All orientations are expressed in the existing Cartesian cooling frame. The solid and dashed colored lines mark the two members of each pair. The dots mark their downstream ends.

The time-averaged model uses optical frequency offsets of 75/85, 95/105, and 115/125 MHz relative to the nominal carrier. All six tones are distinct, with a minimum spacing of 10 MHz. It evaluates scalar, vector, and tensor polarizabilities separately at each beam's actual optical frequency. The static average drops every within- and cross-pair beat term. The angled reference retains coherent interference within each pair and the same nominal carrier, pair-center offsets, total power, and waist.

## Convention and normalization

For one pair, let `û` be its original grating axis, `k̂` its bisector, and `v̂ = k̂ × û`. The positive-displacement beam uses `ε₊ = (û + i v̂)/√2`. Its conjugate defines the other helicity. The simulator's spin-intensity vector is `Re[i(E* × E)/2]`. In intensity-normalized field units, the two incoherent circular beams therefore give `−(I₊ − I₋)k̂/2`. The simulator multiplies this spin by `αᵛ/(2 c ε₀ μB gF F)` to obtain the fictitious field. The implemented pair field is `−(αᵛ₊ I₊ − αᵛ₋ I₋)k̂/(4 c ε₀ μB gF F)`. For equal vector polarizabilities this reduces to the requested intensity difference with prefactor `−αᵛ/(4 c ε₀ μB gF F)`. Reversing both helicities reverses the pair field. The ground and excited calculations use their own polarizability, Landé factor and F.

Per pair, the central gradient of the intensity difference is `(4d/w²) I₀ exp[−d²/(2w²)] û`, with `I₀ = 2Pbeam/(πw²)`. The exact two-tone gradient uses the intensity-weighted sum of the two vector polarizabilities in the derivative. Equal intensities can give a small residual field at the origin because the two polarizabilities differ. The viewer sums the actual Gaussian envelopes and derivatives.

The scalar energy uses the intensity sum, `−Σαˢ I/(2 c ε₀)`. Each circular pair contributes `(I₊ + I₋)(1/6 𝕀 − k̂ k̂ᵀ/2)` to the polarization quadrupole. The tensor calculation contracts the polarizability-weighted sum with the simulator's symmetrized spin products. The displayed tensor levels are eigenvalues of that tensor term in frequency units. The field, scalar, and tensor quantities refer to separate terms in the light shift. The ground F = 1/2 tensor term vanishes.

## Diagnostics

The signed field and gradient entries share scales across geometries. Vector arrow lengths use the same scale and show the projection into the selected plane. The linear extent is the distance along each positive Cartesian axis for which the field stays within 10% of the tangent prediction. The first maximum is the first local maximum of field magnitude on that axis. The peak magnitude is a sampled estimate over a cube spanning ±3 waist radii and the fine axial scans. The viewer displays both gradient matrices and singular values.

For the excited manifold at the defaults, the displaced central gradient has singular values of approximately **0.06939, 0.03470, and 0.03469 T/m**, versus **0.9646, 0.4927, and 0.4925 T/m** for the angled reference. Its gradient norm is **7.14%** of the angled value. The linear extents along x, y, z are about **97, 60, and 55 µm**, versus **15, 12, and 11 µm**. The displaced field's first axial peaks occur at **208, 130, and 148 µm**. The central excited scalar shift is **−412 kHz**, and the tensor-only levels are **±9.92 kHz**, each twofold degenerate. The independently calculated central gradients agree with finite differences to better than 10⁻⁹ relative in the displaced model.

These diagnostics describe static optical fields and energies. Mechanical confinement needs a separate force and damping analysis.

The default sampled excited-state field peaks are **8.83 µT displaced** and **19.34 µT angled**. Ground-state peaks are **4.03 × 10⁻¹⁴ T** and **8.83 × 10⁻¹⁴ T**, respectively. At the three default angled reference carriers, the ground polarizabilities are approximately αˢ = 1.831 × 10⁻³⁹ SI, αᵛ = 3.568 × 10⁻⁴⁸ SI, and αᵀ = 0. The excited values span αˢ = (2.916–2.918) × 10⁻³⁶ SI, αᵛ = (4.350–4.353) × 10⁻³⁶ SI, and αᵀ = −(2.806–2.808) × 10⁻³⁷ SI.

Use `julia OOTDisplacedVisualizer.jl --scattering` for the stationary in-plane scattering force. The plot uses all three displaced auxiliary pairs and the six default 556 nm cooling beams. The dressed-state calculation includes scalar, vector, and tensor shifts and subtracts stimulated-emission momentum from absorption momentum. The plot spans ±200 µm on both axes in the grating-frame slice u = x and v = (y + z)/√2.

In the combined plot, the angled pairs use coherent carriers at offsets 80, 100, and 120 MHz. The displaced beams use 75/85, 95/105, and 115/125 MHz. The closest displaced–angled beat is 5 MHz. The plot adds the two time-averaged Stark Hamiltonians and contains no displaced–angled cross terms.
