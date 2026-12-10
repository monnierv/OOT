# Transverse OOT technical noise model

The current study fixes the background magnetic field to zero at all times.
The local fictitious field and vector Stark term are active.

Use independent physical source processes and mix them into the beam channels
with a correlation matrix. Center each AC realization over the measured record
and normalize to its specified RMS. Hold static alignment errors fixed within a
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
- Separate master power fluctuations from individual branch transmission and
  fixed imbalance. Use a multiplicative power model and preserve total pair
  power for pure imbalance tests.
- Rotate each perturbed beam's propagation direction and polarization
  together. Model independent polarization errors in its transverse basis.
  Update the Gaussian axis and beam origin using the same optical pivot
  geometry. Recompute both the fringe wavevector and polarization coherency.
- Set the background field to zero in both local Hamiltonians.

## Sampling and diagnostics

A 250 ms record resolves Fourier bins about 4 Hz apart. Represent slower
variations by offsets or an explicitly evaluated drift. A 10 µs step gives
50 samples per cycle at 2 kHz. A first study can use colored broadband noise
through 2 kHz and narrow components at 60, 120 and 180 Hz. Frequencies, PSD
slopes, and line-to-continuum power should be replaced with measured spectra
once the relevant in-vacuum optical and magnetic transfer functions are known.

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

The nominal point is the current transverse initializer with 1479.7646 nm,
51.508 mW, a 200 µm auxiliary waist, a 10 mrad half-angle, and saturation 0.75
per cooling beam. This matches the existing reference. Optional gravity,
auxiliary photon scattering and repumping are off in this comparison.

Mechanical PSDs use a 100 Hz knee and inverse-square falloff above the knee.
The adverse path case multiplies that PSD by 100 from 800 to 1200 Hz before RMS
normalization. For a source with mains peaks, nominal pre-normalization
variance weights are 75% broadband, 20% mains (relative peak RMS 1:0.5:0.25 at
60, 120, 180 Hz) and a 5% drift weight. The drift is a 0.7 Hz sinusoid sampled
over the record. The actual variance shares vary with seed, especially for the
short drift segment. Electronic background spectra are flat within their
stated bands. The full records are saved to permit direct measurement of the
finite-record spectrum and correlations.

The combined runs use these engineering estimates. They are not measured
laboratory specifications.

| Input | Low | Moderate | High |
| --- | ---: | ---: | ---: |
| Differential path noise per pair (nm RMS) | 5 | 25 | 100 |
| Relative intensity per beam (% RMS) | 0.1 | 0.5 | 2 |
| Beam pointing per transverse axis (µrad RMS) | 1 | 10 | 25 |
| Cooling frequency (kHz RMS) | 5 | 20 | 40 |
| Auxiliary frequency (kHz RMS) | 10 | 100 | 1000 |
| Polarization fluctuations (degrees RMS) | 0.05 | 0.2 | 1 |
| Static path offset magnitude (nm) | 10 | 50 | 100 |
| Static within-pair imbalance (%) | 1 | 5 | 15 |
| Static angular misalignment (µrad) | 10 | 100 | 200 |
| Static cooling detuning error (kHz) | 5 | 25 | 50 |
| Polarization extinction ratio (dB) | 35 | 25 | 20 |

The Extreme preset doubles each High dynamic RMS and static error
amplitude while reusing its spectral shapes and bandwidths. Its
polarization impurity doubles in electric-field amplitude, which changes
the extinction ratio from 20 dB to 13.98 dB. Its background field is zero.
The High and Extreme runs use the same technical seed for the comparison.

The engineering model uses a 20 cm steering lever and a 20 cm auxiliary
differential optical delay. Its RF differential frequency brackets are
0.1, 0.5, 2 and 4 Hz RMS for Low, Moderate, High and Extreme, respectively. These are engineering assumptions. Both members of each
coherent auxiliary pair have the same instantaneous optical carrier in the
field envelope and polarizability lookup. At these RF differences the
fractional wavevector splitting is below 10⁻¹³, so the differential RF trace
enters through accumulated phase. Carrier-induced polarizability changes use
a local first derivative with a 1 MHz symmetric stencil. Noise above the
modeled bands is outside these runs. An effective optical lineshape correction
requires a measured high-frequency frequency-noise spectrum, while additional
mechanical heating requires the transfer function and noise PSD near the
relevant resonances.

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
