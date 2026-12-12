# Short bare-detuning scan at the provisional default (1539.1 nm, 18.7 mW), 20 atoms, 50 ms, noiseless.
include(joinpath(@__DIR__, "..", "..", "OOT.jl"))
using .OOT, Random, LinearAlgebra, Printf
BLAS.set_num_threads(1)
const N = 20
starts = OOT.central_load_positions(Xoshiro(30210), N, 30e-6)
for det in parse.(Float64, split(get(ENV,"DETS","250e3,350e3,450e3,550e3"),","))
    c = OOT.initialize_oot(; geometry=:transverse, atom_count=N, detuning=det, total_steps=5000)
    t = @elapsed r = OOT.simulate(c; initial_positions=starts, rng=Xoshiro(40300), parallel=true)
    s = OOT.containment_summary(r); cl = s.sustained_cloud
    @printf("bare %+5.0f kHz | sustained %2d/%d escaped %2d | T %s µK rms %s µm | %.0f s\n", det/1e3, s.sustained, N, count(r.escaped),
        isnothing(cl) ? "–" : @sprintf("%.1f",1e6cl.kinetic_temperature), isnothing(cl) ? "–" : @sprintf("%.1f",1e6cl.rms_position), t)
end
