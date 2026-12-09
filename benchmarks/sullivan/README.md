# Sullivan OOT benchmark validation

These tests compare the Julia framework to Sullivan et al., *Magneto-optical trapping of neutral atoms in a light-induced effective magnetic field*, with separate calculations where the journal description and the archive differ. [Article](https://doi.org/10.1103/hb72-ym3s) · [Source and data archive](https://zenodo.org/records/18776108)

| Stage | What was reproduced | Quantitative result |
| --- | --- | --- |
| 1 · Geometry and field | Sixteen optical modes in four quad beams, exact Gaussian intensities, dispersive vector polarizability and quadrupole gradient | Physical axial magnitude 10.6243 G/cm at 2 W and 1 cm. The full-field derivative agrees with the analytical gradient to \(6.7\times10^{-9}\) relative at a 1 µm step. The Fig. 2 code gives 10.6621 G/cm at its 2.00711 W setting. |
| 2 · Fig. 2 acceleration maps | Independent steady-state rates on the same axial positions and velocities | Maximum peak-normalized discrepancy \(1.68\times10^{-8}\). Archived cooling saturation is 0.010 where the paper states 0.1. |
| 3 · Fig. 2 trajectories and capture | Both traps, all 22 trajectory labels, two integrators and position-dependent capture | Under the archived update, OOT 11.9304 m/s and MOT 10.0321 m/s versus published 12.0 and 10.1. Under the physical equations and the same endpoint criterion, 14.6521 and 15.1908 m/s. The archived update advances position twice. |
| 4 · Fig. 3 scaling | Independent four-panel calculation over the 50 × 50 power and waist grid | Maximum relative disagreement \(8.44\times10^{-9}\) under archive conventions. The physical field gives a 3.4% smaller gradient because the archive sets \(g_F=1\). The depth-optimal waist at 2 W is 0.697 cm in the physical model, while the archive draws its guide through 1 cm. The plotted temperature is an analytical increment. |
| 5 · Fig. 4 | Stochastic ensemble benchmark, switch-alias checks, shared event-kernel control, and 5-state optical Bloch force trace | Fig. 4(b) differs by at most 0.0566 mK and 15.0 µm, both within two combined SEM. Fig. 4(a) agrees to 0.00222 in normalized force above 100 ns under the saved normalization, which differs from the source-derived reference. See the [Fig. 4 report](ensemble/README.md). |

The early stages validate beam geometry, optical spin, vector Stark conversion, gradient extraction, stationary scattering, and deterministic mechanics against mutually independent calculations. Fig. 4(b) tests the directional absorption, diffusion and kick-drift mechanics of the specific coarse-grained model used to produce the archive. The shared event-kernel control uses the transverse simulator’s motion integrator and state-resolved jump sampler with the broad-line ytterbium adapter. The independent Fig. 4(a) Lindblad calculation tests transient force buildup for the single selected archived phase-space point. It does not establish a universal switching-time cutoff.

The comparison does not establish quantitative temperature or retention of the narrow-line transverse OOT. It uses a different linewidth, auxiliary transition, intensity envelope, field topology, atom mass and spin structure. The stochastic archive has a unique cooling ground state and no resolved population history. Hyperfine-state mixing, long-lived-state leakage and repumping, tensor-induced changes to transition strengths, realistic polarization or pointing noise, and coherent multibeam spin dynamics still require their own controls. The shared-kernel run provides a limited check of optional recoil and state-resolved mechanics, rather than a full determination of which individual mechanisms account for all archive-to-full-model differences.

## Artifacts

- [Field benchmark and derivation](../../figures/sullivan_field/README.md)
- [Acceleration grid and force residuals](acceleration/README.md)
- [Trajectories and capture boundaries](trajectory/README.md)
- [Power, waist and detuning scaling](scaling/README.md)
- [Switching, ensemble statistics and transient optical force](ensemble/README.md)

## Native-model Fig. 4(b) follow-up

The [native state-resolved benchmark](native/README.md) uses the published physical quad beams, calculated Stark Hamiltonians and forces, and the transverse OOT’s motion and quantum-jump primitives. The archived-method reproduction above provides a distinct reference. The native 100-atom OOT at 33.3 µs gives 0.765 mK and 245 µm origin-referenced axial radius. The native steady-state and trajectory calculations find about 273–278 µm of axial displacement from directed auxiliary absorption. A separate run finds an 89 µm centered width near the end of the simulation.
