# Noiseless transverse OOT with the auxiliary light blue of 3P1 -> (6s5d)3D1,
# at the wavelength whose 3P1(F=3/2) vector polarizability equals that at the
# 1479.734 nm default. Short comparison run: 20 atoms, 50 ms, same seeds.
include(joinpath(@__DIR__, "..", "..", "OOT.jl"))
using .OOT, Random, LinearAlgebra, Printf
BLAS.set_num_threads(1)
const N = parse(Int, get(ENV, "OOT_ATOMS", "20"))
const STEPS = parse(Int, get(ENV, "OOT_STEPS", "5000"))   # 10 µs steps
const RADIUS = 30e-6
const LAMBDA_3D1 = 1538.976907e-9
# (label, wavelength, bare detuning, auxiliary power). The excited scalar shift
# at 1538.977 nm is about +648 kHz × (P / 51.5 mW).
cases = [("1479.734 nm, 51.5 mW, default", nothing, OOT.TRANSVERSE_DETUNING, OOT.TRANSVERSE_POWER),
         ("1538.977 nm, 51.5 mW, +445 kHz", LAMBDA_3D1, 445e3, OOT.TRANSVERSE_POWER),
         ("1538.977 nm, 51.5 mW, +300 kHz", LAMBDA_3D1, 300e3, OOT.TRANSVERSE_POWER),
         ("1538.977 nm, 30.9 mW, +189 kHz", LAMBDA_3D1, 189e3, 0.6OOT.TRANSVERSE_POWER),
         ("1538.977 nm, 20.6 mW, +69 kHz",  LAMBDA_3D1, 69e3,  0.4OOT.TRANSVERSE_POWER)]
starts = OOT.central_load_positions(Xoshiro(30210), N, RADIUS)
for (name, λ, detuning, power) in cases
    c = OOT.initialize_oot(; geometry=:transverse, atom_count=N, auxiliary_wavelength=λ,
        auxiliary_power=power, detuning, initial_temperature=10e-6, total_steps=STEPS, record_interval=10)
    lin = OOT.local_force_coefficients(c)
    t = @elapsed r = OOT.simulate(c; initial_positions=starts, rng=Xoshiro(40300), parallel=true)
    s = OOT.containment_summary(r)
    T(cl) = isnothing(cl) ? NaN : 1e6*cl.kinetic_temperature
    R(cl) = isnothing(cl) ? NaN : 1e6*cl.rms_position
    @printf("%-32s maxReλ %8.3g | sustained %2d/%d endpoint %2d/%d escaped %2d lost %2d | T_sust %6.1f µK rms_sust %5.2f µm | T_all %6.1f µK | R_abs %.3g s⁻¹ | %.0f s\n",
        name, maximum(real, lin.eigenvalues), s.sustained, N, s.endpoint, N, count(r.escaped), count(r.lost),
        T(s.sustained_cloud), R(s.sustained_cloud), T(s.whole_cloud), s.absorption_rate, t)
end
