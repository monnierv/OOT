# Sullivan et al. Fig. 3 scaling benchmark

The [published article](https://doi.org/10.1103/hb72-ym3s) gives the central gradient in Eq. (3) and describes the assumptions and operating line in Fig. 3. The [Zenodo archive](https://zenodo.org/records/18776108) contains both the PNG and its generator, `Data Upload/code/figure_3_contour.py`. Fig. 3 has no separately saved numerical grid. `archive_reference.py` evaluates the original functions from the ZIP to recover those arrays. `compare.jl` independently evaluates the stationary scattering expression using the archived conventions and then repeats the calculation with the validated three-dimensional Gaussian optical field and SI constants.

## Archive conventions

The 50 logarithmic powers span 0.0001–100 W. The 50 logarithmic waists span 0.0316228–3.16228 cm. Both include endpoints. At every point the archive uses a single positive detuning magnitude, \(|\Delta_s|=10\Gamma_s=3.00\times10^8\) rad/s, and \(d=w\), \(\theta=45^\circ\). The geometry has sixteen equal-power optical modes. Each mode has nominal peak intensity \(P/(8\pi w^2)\). The cooling rate uses six spatially uniform contributions to saturation, \(s=0.1\) per beam and \(\Delta_c=-\Gamma_c/2\). The archived Fig. 2 value of 0.010 does not apply here. The Fig. 3 script takes \(\Gamma_c=2\pi\times29.13\) MHz from `ytterbium.py\), while the article quotes \(1.76\times10^8\ \mathrm{s}^{-1}\) in its setup description.

| Panel | Exact archived quantity | Source lines |
| --- | --- | --- |
| (a) | Positive axial secant \(B(z_1)/z_1\), in G/cm after conversion. Transverse quadrupole gradients have half the magnitude. | 75–83, 142–159, 247–249 |
| (b) | Maximum stationary axial scattering acceleration \(\max_z |F_z(z,0)|/m\) | 86–92, 100–103, 251–253 |
| (c) | One-sided scattering work \(\left|\sum_i F_z(z_i,0)\,\delta z\right|/k_B\), displayed in mK | 115–119, 255–257 |
| (d) | Analytical temperature increment \(\Delta T\) from auxiliary recoil diffusion, displayed in mK | 133–140, 259–264 |

Panels (a–c) sample 1000 axial points from 0 to \(10w\), so \(z_1=10w/999\). The archived (c) rectangle sum integrates the stationary scattering force. This work is a one-dimensional depth proxy for a velocity-dependent force. Panel (d) has no stochastic ensemble, trajectory, timestep, recoil generator, or averaging window. It estimates an additive temperature increment. For context the archived cooling linewidth gives \(T_D=0.699\) mK and the white contour is placed at 0.75 mK. A nominal \(T_D+\Delta T\) estimate gives 0.749 mK at 2 W and 1 cm. There is no statistical sampling uncertainty in the panel.

## Equations and scaling

Write \(u=2z\sin\theta/w\), and let \(k_s\) and \(k_c\) denote the auxiliary and cooling wavenumbers. The archived axial field proxy is

\[
B_z=\frac{P\Gamma_s}{2\mu_B c k_s^3w^2|\Delta_s|}
\cos\theta\,\sinh u\,e^{-(1+u^2)/2}.
\]

Taking the derivative at zero gives the axial magnitude in Eq. (3), with \(g_F=1\) in the archive. For the physical magnetic-field equivalent, divide the field by \(g_F=1.035\). To calculate the cooling transition shift in the physical model, multiply by \(g_F\mu_B\). The near-exact cancellation between these conventions explains why the acceleration and depth can agree much more closely than the plotted magnetic-field magnitudes. Small differences persist because the archived generator uses rounded \(c\), \(\hbar\), and \(k_B\), coarser spatial sampling, and an axial Gaussian without diffraction. The physical branch retains the stage 1 sign convention and plots magnitudes.

\[
|G_{zz}|=\frac{P\Gamma_s\sin(2\theta)}{2\sqrt{e}\,g_F\mu_B c k_s^3 w^3 |\Delta_s|}.
\]

One factor \(w^{-2}\) comes from the irradiance and another \(w^{-1}\) from the derivative. The overlap factor for a general separation is \((d/w)e^{-(d/w)^2/2}\), maximized at \(d=w\). The angular factor is maximized at \(45^\circ\). The validated field gives numerical log slopes of 1.00000000, −2.99999999, and −1.00000000 with respect to P, w, and detuning over the tested near-line ranges. The fixed-gradient sweep solves for P by linearity and compares it to \(2\,\mathrm{W}(w/1\,\mathrm{cm})^3|\Delta_s|/(10\Gamma_s)\). Agreement is within \(2\times10^{-9}\) in relative power over the sampled waists and detunings from 1 through 1000 linewidths **inside the unsaturated dispersive model**.

The latter agreement at one linewidth is a model property. Including the Lorentzian dispersive response in a weakly driven isolated line would multiply the \(1/\Delta_s\) response by \(1/[1+(\Gamma_s/(2\Delta_s))^2]\), giving a 20% reduction at one linewidth and 0.249% at ten. A large peak ratio \(s_{\rm aux}/[1+4(\Delta_s/\Gamma_s)^2]\) also invalidates the linear response. With the archive’s linewidth convention for \(s_{\rm aux}\), the nominal ratio is about 0.40 per mode, and above unity in parts of the plotted grid. This ratio is a diagnostic and does not account for coherent coupling among modes or sublevel strengths. The optical model also predicts a 0.747% change in required power at \(10^7\Gamma_s\) from the frequency-dependent polarizability and beam wavelengths. A single-line physical interpretation at such far detunings would require checking other transitions. Holding d fixed while varying w changes the overlap factor and breaks simple cubic waist scaling.

For \(x=g_F\mu_B|B_z|/(\hbar\Gamma_c)\) and \(A=2+6s\), subtracting the two Lorentzians at the archived bare detuning gives the force magnitude

\[
|F_z|=\frac{\hbar k_c\Gamma_c s}{2}\,
\frac{8x}{(A+4x^2)^2-16x^2}.
\]

At small x, this is linear in \(P/(|\Delta_s|w^2)\). The spatial integral brings in another factor of w, giving \(U_{\rm eff}\propto P/(|\Delta_s|w)\). At the archived parameters the linear force overestimates the peak by about 5% once the peak x reaches 0.248, corresponding to \(P\) about \(1.81\,\mathrm W(w/1\,\mathrm{cm})^2\) at ten linewidths. More precisely, the full force is 95% of the linear prediction there. The local force reaches its maximum at \(x=0.57323\) and then decreases as both beams move off resonance. Raising the field beyond that point pushes the peak out to other positions and narrows the strongly restoring intervals. Reducing waist too far also reduces the range of the force contributing to the work integral.

The heating formula, after substitution of the archive’s saturation definition, is

\[
\Delta T=\frac{3P}{2 k_B c k_s k_c^2w^2}
\left(\frac{\Gamma_s}{|\Delta_s|}\right)^2.
\]

This gives \(\Delta T\propto P/(w^2\Delta_s^2)\) directly and \(\Delta T\propto w/|\Delta_s|\) at fixed gradient in the leading-order regime.

## Operating line and optima

Define \(q=P(1\,\mathrm{cm}/w)^2\) at \(|\Delta_s|=10\Gamma_s\). The archive draws its red diagonal from literal endpoint coordinates. On log axes it is \(q=2\) W. The numerical model yields a similar \(w\propto\sqrt P\) locus with a different coefficient.

| Criterion | Archived model | Validated field |
| --- | ---: | ---: |
| Maximize depth by varying waist at fixed power, q (W) | 4.109 | 4.112 |
| Maximize depth by varying power at fixed waist, q (W) | 5.907 | 5.912 |
| First reach the continuous peak-acceleration plateau, q (W) | 4.173 | 4.177 |
| Peak-acceleration plateau (m/s²) | 23,958 | 23,971 |

At fixed power the depth objective is proportional to \(\int F(q,u)\,du/\sqrt q\). At fixed waist it is proportional to \(\int F(q,u)\,du\). The archive’s red guide yields 82.7% of the optimized depth at fixed power. At 2 W the best waist is 0.698 cm in the archive and 0.697 cm with the validated field, versus the guide's 1 cm. For peak acceleration the approximately optimal locus marks the **start of a plateau**. Once the maximum field exceeds the resonant-force optimum, some axial position still crosses it. A discrete grid can show small variations along that plateau. At other detunings the optimum P scales with \(|\Delta_s|\) at fixed waist as long as the dispersive and stationary-force assumptions hold.

## Numerical agreement

| Nominal 2 W, 1 cm | Archive | Validated field and SI constants | Maximum Julia versus archive relative error over 2500 points under archive conventions |
| --- | ---: | ---: | ---: |
| Axial gradient magnitude (G/cm) | 10.9988 | 10.6243 | \(8.44\times10^{-9}\) |
| Peak axial acceleration (m/s²) | 16020.6 | 16017.8 | \(3.67\times10^{-11}\) |
| Effective depth (mK) | 4678.84 | 4675.59 | \(6.08\times10^{-12}\) |
| Temperature increase (mK) | 0.0501311 | 0.0500921 | \(1.78\times10^{-15}\) |

At the nominal point, increasing the axial sampling from 4001 to 16001 points changes peak acceleration by 0.012 m/s² and depth by 0.00336 mK. Increasing the integration support from 6w to 10w at fixed spatial resolution changes depth by about \(3\times10^{-10}\) mK. The centered-difference gradient at step \(10^{-6}\) m agrees with the analytical full-field derivative to \(6.7\times10^{-9}\) relative. The heating formula has no spatial quadrature or statistical uncertainty. The physical-versus-archive maximum signed and RMS discrepancies across the complete grid are in [errors.txt](errors.txt).

## Reproduction and outputs

From this directory with NumPy, Julia, and CairoMakie available:

```sh
python3 archive_reference.py "/path/to/Data Upload.zip"
julia --threads=4 compare.jl
```

- [Four-panel archive reproduction and contour overlay](archive_reproduction.png)
- [Validated-field comparison, contour overlay, and optimized-waist line](comparison.png)
- [Four residual maps](residuals.png)
- [All numerical grids](comparison_grid.csv)
- [Error metrics](errors.txt) and [scaling, optima, and convergence diagnostics](scaling.txt)
