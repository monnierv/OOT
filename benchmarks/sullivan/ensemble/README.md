# Sullivan et al. Fig. 4 benchmark

The primary comparison uses an independent Julia implementation of the model in the [public archive](https://zenodo.org/records/18776108). A second calculation uses the quantum-jump and motion primitives shared with the transverse OOT. The [paper](https://doi.org/10.1103/hb72-ym3s) and the archive use several different physical settings.

## Fig. 4(b) archived model

| Parameter | Archived value |
| --- | --- |
| Number of atoms | 100 per condition |
| Initial conditions | Independent normal distributions with zero means, spatial SD 10 µm on each axis, velocity SD \(\sqrt{k_BT/m}\) at 1 µK |
| Nominal duration and clock | 10 ms, with 999 stored advances of 10 µs and 100 mechanical substeps of 0.1 µs per advance |
| Actual recorded times | Labels 0–9.98 ms, states after the advance at 0.01–9.99 ms |
| Auxiliary | 1077 nm, 1 mm waist, \(S=50\), \(\Delta_s=10\Gamma_s\), \(\Gamma_s=3.0\times10^7\,\mathrm{s^{-1}}\) |
| Cooling | 399 nm, 1 cm waist, \(s=0.1\) per beam, detuning \(-\Gamma_c/2\), \(\Gamma_c=1.76\times10^8\,\mathrm{s^{-1}}\) |
| Mass in dynamics and statistics | \(171\times1.67\times10^{-27}\) kg |
| Gravity | Disabled |
| MOT gradient | \(\operatorname{diag}(-0.213,-0.213,+0.426)\) T/m |
| OOT on-times | 0.003333, 0.03333, 0.3333, 3.333, 33.33, 66.67, 166.7, 333.3, 666.7, 1667, 3333 µs |

The paper’s 1 cm auxiliary waist, 2 W and \(^{174}\mathrm{Yb}\) are distinct from the ensemble archive. The synthetic field amplitude is specified through \(S\), with no power in watts stored. Its simplified spatial profile uses local Cartesian polarization \((1,ix/w,0)\) under one Gaussian envelope. The published physical displaced-Gaussian configuration is reproduced separately. The plots in this directory preserve both conventions.

For the synthetic switched profile the instantaneous field is four times that quad’s contribution to the continuous four-quad sum. The same factor is applied to its scattering rate. The calculated cycle-average central gradient is \(\operatorname{diag}(-0.213188,-0.213188,+0.426375)\) T/m, consistent with the stored MOT gradient to 0.0882%. With physical Gaussian modes the instantaneous power of the active quad is the full optical budget. The finite-Rayleigh sum and average of the four instantaneous fields agree to roundoff. Gradient matching at a 1 mm waist requires approximately 8.02 mW in that physical configuration. The separate 2.09 mW conversion of archived S using the partial line strength is an intensity convention and does not make the two spatial profiles equivalent. [Field and force checks](field_check.txt)

The archived instantaneous rates project each beam onto the three local Zeeman transitions and use a shared sum of all six cooling saturation parameters in the Lorentzian denominator. For each substep, independent Poisson counts provide directed absorption kicks. Isotropic spontaneous recoil is represented by a 3D normal kick with component variance \(N_{\mathrm{cool}}(\hbar k_c/m)^2/3\). An independent 3D normal kick provides auxiliary diffusion, with component variance \(2\bar N_{\mathrm{aux}}(\hbar k_s/m)^2/3\), using the source’s approximate cooling excited fraction. The archive updates velocity before position. The archived ensemble has no explicit molecular or hyperfine population dynamics, stimulated-emission events, coherent spin evolution, or state-dependent mechanical forces. For this \(J=0\rightarrow1\) cooling transition there is a unique ground magnetic state. The archived MOT pickle has no auxiliary switching settings, while the released concurrent-rate function indexes them unconditionally. The MOT reproduction uses the stored linear field and zero auxiliary recoil.

The archive-style clock evaluates a single phase at each step start. The two shortest intervals cannot be resolved by that clock. The resolved comparison splits steps at every switching boundary for the other nine interval values. For the two shortest it averages **rates over four instantaneous fields**, then samples those rates. Each channel’s expected count at fixed position and velocity is the sum of four Poisson expectations. In the rapidly switched approximation the slow mechanical degrees of freedom are held fixed over a switching cycle. The 33.3 ns explicit comparison tests this assumption at 25 ns mechanical resolution with split boundaries. The field check also compares a separate approximation that evaluates rates at the averaged field. For example the two axial accelerations differ by about 2.19 m/s² at the representative off-center moving point in that check. This is a local check and does not make the averages interchangeable.

The paper’s plotting functions use atom-level axial statistics \(T_z=(m/k_B)\langle v_z^2\rangle_{i,t}\), \(R_z=\langle\sqrt{\langle z^2\rangle_t}\rangle_i\), with population SD divided by \(\sqrt{N}\) error bars. Neither statistic subtracts a centroid. The time traces use instantaneous ensemble RMS instead of mean single-atom temporal RMS. The survival diagnostic is a geometric 1 mm sphere throughout, evaluated at substeps for Julia and at stored snapshots for the archive. It is additional to Fig. 4(b), and carries no speed cut. The archive does not store the initial random seed and only records the state after the first advance. The Julia comparisons share the initial draw across configurations, with a separate dynamics stream for each atom.

## Fig. 4(a)

The archive’s caption describes ten atoms with Gaussian position and velocity spreads of 5 mm and 10 m/s. The archived inset generator instead selects a single fixed position (−1.55, 2.85, −0.423) mm at zero velocity, enables incoherent addition of separate cooling-beam integrations, sets a 1 cm auxiliary waist, \(S=500\), \(|\Delta_s|=100\Gamma_s\), and uses \(s_c=0.010\). The supplied data contain one time trace of six separate force contributions. The time axis is elapsed beam-on time from a prepared ground state. This trace is not a stochastic ensemble switching simulation.

The independent Lindblad calculation uses a five-state density matrix, with three intermediate magnetic substates, the electric-dipole couplings of both optical transitions, and spontaneous decay for both excited manifolds. The selected quad remains on over the integration interval. Each of the two axial cooling-beam contributions is solved separately. The other four have zero axial momentum in this geometry. The archived comparison evaluates \(\sum_i\bar F_{z,i}(t)/F_{z,\mathrm{ref}}\). [Saved normalization](archive_obe_normalization.txt)

## Reproduction

```sh
python3 reference.py "/path/to/Data Upload.zip"
python3 rate_reference.py "/path/to/Data Upload.zip"
julia --threads=8 ensemble.jl
julia --threads=8 ensemble.jl checks
julia field_check.jl
julia --threads=8 shared.jl
OPENBLAS_NUM_THREADS=1 python3 obe.py
python3 plots.py
```

The Python scripts use NumPy, SciPy and Matplotlib. The Julia shared comparison includes the existing state-resolved Sullivan adapter. The independent archive-style ensemble requires only Julia standard libraries. See the [consolidated validation report](../README.md).

### Optical Bloch force comparison

Using the archived saved effective-field normalization, the independent force ratio is 0.9360 at 100 ns, 1.0387 at 1 µs, and 1.0480 at 5.46 µs. Corresponding archived values are 0.9337, 1.0384, and 1.0480. The largest absolute difference for elapsed times at or above 100 ns is 0.00222 in the normalized ratio. Halving the solver's maximum step changes the ratio by less than \(4.9\times10^{-8}\). The archived curve enters the ±5% band at 116.4 ns and remains there over the saved window.

The saved OBE force curve and saved rate-model normalization are distinct validation targets. Independently evaluating the literal generator's effective-field reference yields \(+1.03714\times10^{-5}\) in recoil-force units, compared with stored \(-3.04461\times10^{-5}\). The stored reference is used to reproduce the plot. Neither normalization was fitted. Both ratios appear in the numerical CSV. The literal generator and saved scalar thus differ in sign and magnitude, even though the independently integrated OBE force agrees closely with the stored raw force. The benchmark establishes the reported crossover for the archived plotted normalization and selected point only. [OBE plot](fig4a_force.png) · [Raw-force normalization check](obe_validation.txt)

### Shared state-resolved control

The existing Sullivan state-resolved adapter calls the transverse OOT’s `advance_motion`, `sample_quantum_jump`, and photon-emission direction routines. The geometry and spin-1 transition operators in this adapter are specific to Sullivan. The benchmark switches physical Gaussian quads at 33.33 µs and splits mechanics at edges. It uses the physically identified mass of \(^{174}\mathrm{Yb}\), 29.13 MHz cooling linewidth in ordinary frequency, and the vector response computed by the same dynamic polarizability machinery used in the transverse code. Its 1 mm physical optical setup is gradient-matched to the Fig. 4(b) archive. It evolves discrete absorption and stimulated-emission events and spontaneous decay with evolving excited amplitudes. Scalar and tensor Stark forces, auxiliary coherent spin dynamics, and a separate conservative-force model are absent from this control.

With 10 atoms and 1 ms, the switched, shared-kernel model gives \(0.482\pm0.041\) mK and \(25.0\pm3.7\) µm without auxiliary recoil. With auxiliary recoil and associated jumps the estimate is \(0.603\pm0.064\) mK and \(38.8\pm6.0\) µm. The matched shared MOT gives \(0.616\pm0.102\) mK and \(29.7\pm4.6\) µm. The auxiliary-enabled run has approximately 317 auxiliary events per atom per millisecond. The differences include finite ensemble variability, and the short runs include startup. This comparison turns on one extra process within the shared event model. It does not isolate optical coherences, stimulated emission, and the change of optical profile from one another relative to the archive. [Shared event-kernel results](shared_dynamics.csv)

## Fig. 4(b) results

| Condition | Archived \(T_z\) (mK) | Julia \(T_z\) (mK) | Archived \(R_z\) (µm) | Julia \(R_z\) (µm) |
| --- | ---: | ---: | ---: | ---: |
| MOT | 0.868 ± 0.017 | 0.826 ± 0.014 | 55.5 ± 0.9 | 54.0 ± 1.0 |
| OOT, 3.33 µs | 0.851 ± 0.015 | 0.845 ± 0.014 | 57.5 ± 1.0 | 57.7 ± 1.1 |
| OOT, 333 µs | 1.410 ± 0.034 | 1.466 ± 0.037 | 73.6 ± 1.3 | 76.2 ± 1.3 |
| OOT, 667 µs | 1.493 ± 0.045 | 1.437 ± 0.037 | 103.1 ± 2.5 | 107.4 ± 2.6 |
| OOT, 3.33 ms | 1.071 ± 0.023 | 1.017 ± 0.021 | 169.1 ± 7.5 | 154.0 ± 6.2 |

The table uses the resolved or rate-averaged Julia values and one atom-level SEM per entry. Across the 11 OOT conditions, the maximum absolute errors are 0.0566 mK and 15.0 µm, with RMS errors 0.0361 mK and 4.94 µm. All temperature and radius discrepancies are within 1.90 and 1.55 combined SEM, respectively. These are pointwise comparisons with independent ensembles. The uncertainty on the largest-radius difference is about 9.73 µm at one combined SEM. The literal archived clock gives maximum differences of 0.103 mK and 17.9 µm. At the shortest time its sampled phases occupy approximately 27.5%, 22.7%, 27.3%, and 22.5% of the mechanical clock. Averaging the four rates gives equal duty. For the 33.3 ns on-time the resolved 25 ns check gives \(0.882\pm0.016\) mK versus \(0.829\pm0.015\) mK from rate averaging, about 2.4 combined SEM. That is a finite ensemble test with a different stochastic event sequence. The results support the overall fast-switching plateau while leaving residual sampling and model uncertainty for its exact temperature.

At 3.33 µs, halving the step changes \(T_z\) by +0.0246 mK and \(R_z\) by −1.70 µm. At 667 µs the changes are −0.0302 mK and −5.22 µm. Those shifts span about 0.5–1.5 combined SEM. A second random seed gives 0.847 mK and 57.6 µm at 3.33 µs, and 1.442 mK and 107.6 µm at 667 µs. Doubling to 200 atoms at 3.33 µs gives \(0.860\pm0.010\) mK and \(57.4\pm0.7\) µm. Changing only the mass to \(^{174}\mathrm{Yb}\), replacing normal spontaneous kicks by discrete isotropic photon directions, or dropping auxiliary recoil individually changes that fast-switching temperature by at most 0.019 mK in the 100-atom coarse-grained runs. At the same parameter the averaged-field rate variant gives 0.829 mK, versus 0.845 mK for resolved switching. The short shared-kernel model uses different rates and does not inherit these numerical sensitivities.

At 3.33 µs, extending the run to 19.99 ms gives 0.856 mK and 58.9 µm for the full-run averages. At 3.33 ms switching, the corresponding 19.99 ms values are 1.159 mK and 182 µm, with 97/100 atoms remaining within the 1 mm diagnostic sphere throughout. The 9.99 ms fast-switching averages include the cold startup, so they are slightly below the later instantaneous-temperature window averages. At the slowest setting, the 6–8 ms and 8–9.99 ms Julia windows have mean instantaneous temperatures 1.40 and 0.860 mK and RMS widths 193 and 223 µm. Fewer than one full switching cycle fits in 9.99 ms at that setting. The time-averaged result is sensitive to initial switch phase and duration and does not describe a stationary ensemble.

- [Fig. 4(b) comparison](fig4b_comparison.png)
- [Residuals in combined SEM](fig4b_residuals.png)
- [Temperature, radius, and retention versus time](time_evolution.png)
- [Archive parameters](archive_parameters.csv), [comparison statistics](main_summary.csv), and [per-setting errors](differences.csv)
- [Timestep, seed, recoil, atom-count, and duration checks](checks_summary.csv)
