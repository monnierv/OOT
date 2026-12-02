# Three-dimensional optical molasses

The simulation tracks the position, momentum, and internal state of neutral ¹⁷¹Yb atoms. Six uniform 556 nm beams form counterpropagating pairs along x, y, and z. Each beam defaults to 0.05 W/m² and −500 kHz detuning from the F = 1/2 to F′ = 3/2 transition. The model uses a fixed x quantization axis and projects each beam's polarization onto the dipole transitions.

Absorption and stimulated emission depend on the beam's Doppler shift and the transition's Clebsch–Gordan strength. The solver samples absorption, stimulated emission, and spontaneous emission events and applies the corresponding photon recoil in three dimensions. Opposing beams damp velocity, and atoms continue to move through the observation volume. Optional gravity adds a constant acceleration along x.

Initial coordinates and velocity components are sampled independently from Gaussians. The defaults are a 2 mm position standard deviation and a 0.25 m/s velocity standard deviation per axis. Temperatures are calculated from the velocity variance about the mean separately for x, y, and z. Escape is evaluated using the distance from the origin. Endpoint statistics include escaped atoms at the time they cross the boundary.

Run these commands from the OOT directory:

- `julia OOTExperiments.jl` compares the molasses against a light-off control with the same seed and initial conditions. Add `--plot` to open interactive windows for the x-projected trajectories, phase space, and final positions.
- `julia PhysicsTests.jl` checks the beam geometry, transition strengths, damping, ballistic motion, gravity, and recoil.

The rate model treats the beams as incoherent and evolves internal populations through discrete transitions. It assumes uniform beam intensity and freezes transition rates within each interval between integration steps or events.
