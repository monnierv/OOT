# Transverse OOT technical noise model

The background field is static and uniform within each realization. Presets
specify its magnitude. The scheduler applies it along Cartesian +z and passes
it to the existing ground- and excited-state Zeeman Hamiltonians. The local
fictitious field and vector Stark term remain active.

Use independent physical source processes and mix them into the beam channels
with shared and independent Fourier contributions. Normalize the coefficients
to the specified ensemble RMS, preserving finite-record RMS variability. Hold static alignment errors fixed within a
run. Draw new innovations for a repeat and reuse the normalized traces across
noise levels for matched comparisons.

## Physical coupling

- Use one master frequency trace per wavelength and separate RF or branch
  traces only for independently driven branches. Common auxiliary frequency
  changes the optical detuning, wavevector magnitude and polarizability. It
  produces differential phase through unequal branch delays, approximately
  \(2\pi\delta\nu_{\rm master}\Delta L/c\) for slow fluctuations.
- For each auxiliary pair, add the optical path phase and integrate the
  independent branch frequency difference exactly once. With the code's
  \(\Phi=(\mathbf k_1-\mathbf k_2)\cdot\mathbf r+\phi\) convention,
  \(\delta\phi=2\pi\delta L/\lambda-2\pi\int(\delta\nu_1-\delta\nu_2)dt\).
  A shared trace within a pair gives zero direct beat-frequency error.
- For each auxiliary and cooling pair, multiply both beam powers by the
  common intensity factor. Apply differential noise and static imbalance to
  the signed contrast `(P₁-P₂)/(P₁+P₂)` by scaling the two beams oppositely.
  This preserves the total pair power for balanced nominal beams when only
  differential noise or static imbalance is active. Common pair traces keep
  the existing 0.6 shared variance, and differential traces are independent
  from pair to pair.
- Rotate each perturbed beam's propagation direction and polarization
  together. Model independent polarization errors in its transverse basis.
  Update the Gaussian axis and beam origin using the same optical pivot
  geometry. Recompute both the fringe wavevector and polarization coherency.
- Add the EOM relative phase directly. Every current preset has zero independent RF frequency noise, so there is no accumulated RF phase in these presets.

## Sampling and diagnostics

The weighted model synthesizes frequencies in randomly sampled logarithmic
strata and uses independent uniform phases for each innovation. The PSD times
the stratum width sets modal variance. Component weights partition the total
variance, with all components and peaks sharing a single channel RMS budget.
Frequencies below 4 Hz can evolve over 250 ms even though a record of that
length cannot resolve them spectrally. With a 10 µs step, the 5 kHz upper cutoff
has 20 samples per cycle. The Fourier functions can also be evaluated directly
at off-grid times.

See the [spectral validation report](results/technical_noise_spectra/README.md)
for the provisional cutoffs, weights, vibration peaks, and RMS checks.
Configure these in `OOTTechnicalNoise.DEFAULT_SPECTRA` or pass a replacement
via `build_schedule(...; spectra=...)`. The original finite-record generator
is available through `spectral_model=:legacy` or by setting
`OOT_NOISE_SPECTRAL_MODEL=legacy` for the study CLI.

At a 10 mrad half-angle, an isolated phase grating translates by
\(-\delta L/(2\sin\theta_b)\), giving 50 nm of displacement per nm of
differential optical path. One micrometre of geometric translation per grating
axis corresponds to about 20 nm differential path amplitude, or 0.085 rad.
This is a kinematic conversion. A dynamic tolerance requires the mechanical
transfer response and confinement measurements.

Use the phase-derived cell center as the initial guess for the actual
instantaneous three-dimensional force equilibrium. The difference between
those centers detects force changes that pure translation cannot explain.
Use the full local force Jacobian for stability and report cloud widths about
both the equilibrium and cloud centroid. Separate first site exit, mechanical
escape and electronic loss. Report exposure and right censoring for any
lifetime fit.

## Combined run configuration

The nominal point for the historical combined runs was the transverse initializer with 1479.7646 nm,
51.508 mW, a 200 µm auxiliary waist, a 10 mrad half-angle, and saturation 0.75
per cooling beam. This matches the existing reference. Optional gravity,
auxiliary photon scattering and repumping are off in this comparison.

The historical results used the legacy 100 Hz mechanical knee and 60,
120, and 180 Hz peaks, with a 0.7 Hz drift term and per-record RMS normalization.
The weighted model uses pink continua plus five vibration bands. The adverse
case still boosts the mechanical continuum in the 800–1200 Hz band by a
factor of 100 before continuum normalization.

The current budget is specified below. Historical outputs keep their original
settings and remain readable.

| Input | Ideal | Low | Moderate | High | Extreme |
| --- | ---: | ---: | ---: | ---: | ---: |
| Differential optical path per pair (nm RMS) | 0 | 5 | 25 | 100 | 200 |
| Static differential path magnitude (nm) | 0 | 10 | 50 | 200 | 400 |
| Differential RF frequency per auxiliary pair (Hz RMS) | 0 | 0 | 0 | 0 | 0 |
| EOM relative phase (µrad RMS) | 0 | 34.9 | 34.9 | 34.9 | 34.9 |
| Common intensity per pair (% RMS) | 0 | 0.10 | 0.50 | 2.00 | 4.00 |
| Differential intensity contrast per pair (% RMS) | 0 | 0.02 | 0.10 | 0.40 | 0.80 |
| Static within-pair power contrast (%) | 0 | 0.12 | 0.58 | 2.32 | 4.64 |
| Pointing per beam and transverse axis (µrad RMS) | 0 | 1 | 5 | 20 | 40 |
| Static pointing per beam and transverse axis (µrad) | 0 | 20 | 100 | 400 | 800 |
| Cooling frequency (kHz RMS) | 0 | 1.294 | 6.47 | 25.88 | 51.76 |
| Static cooling detuning magnitude (kHz) | 0 | 2 | 10 | 40 | 80 |
| Common auxiliary frequency (kHz RMS) | 0 | 20 | 100 | 400 | 800 |
| Polarization angle (degrees RMS) | 0 | 0.01 | 0.05 | 0.20 | 0.40 |
| Polarization extinction ratio (dB) | Perfect polarization | 42 | 35 | 29 | 26 |
| Static background field (G) | 0 | 0 | 0.25 | 0.50 | 1.00 |

Ideal uses zero polarization impurity, represented internally by infinite
extinction in dB. The steering lever and auxiliary differential optical delay
are both 20 cm. Carrier-induced polarizability changes still use a local first
derivative with a 1 MHz symmetric stencil. Current study outputs default to
`noise_results_updated_budget`.

The phase-derived site used by the trajectory bookkeeper is the intersection
of three local grating fringe planes. The study also samples the full stationary
force near that site and saves the residual, equilibrium estimate and
stability. Mechanical equilibrium can depart from the fringe center in an
imbalanced or magnetically biased trap. The plotted survival uses first exit at
mechanical-step resolution and treats electronic removal as a separate loss
outcome. A later return changes endpoint occupancy but does not undo first exit.

Run a 250 ms, 100-atom configuration from this directory with:

```sh
OPENBLAS_NUM_THREADS=1 julia --threads=8 OOTNoiseStudy.jl moderate 701
```

Positional arguments are level, technical-noise seed, mechanical step count,
atom count, source selector, and optional auxiliary wavelength in nanometres.
The fifth argument accepts `all`, `adverse`,
`phase`, `intensity`, `pointing`, `frequency`, `polarization`, `phase_ac`,
or `phase_dc`. Prefix a source with `without_` to remove only that source.
Keep the Julia thread count fixed for matched random initial momenta and
scattering streams. The trajectories and technical traces are atomically
checkpointed in `noise_results_zero_background/` before the sampled equilibrium analysis runs.
The same directory can be set with `OOT_NOISE_OUTPUT`. The summary and plotting
scripts load these checkpoints without running simulation dynamics again.
