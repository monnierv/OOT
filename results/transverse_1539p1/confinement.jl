# Confinement test at the provisional default (1539.1 nm, 18.7 mW): 20 atoms, 20 ms, noiseless.
# Case 1: mechanics only. Case 2: auxiliary photon scattering with ³P₂ and ³P₀ repumpers.
include(joinpath(@__DIR__, "..", "..", "OOT.jl"))
using .OOT, Random, LinearAlgebra, Printf
BLAS.set_num_threads(1)
const N = 20
const DET = parse(Float64, get(ENV,"DET","350e3"))
starts = OOT.central_load_positions(Xoshiro(30210), N, 30e-6)
for (label, aux) in (("mechanics only", false), ("aux scattering + ³P₂/³P₀ repumpers", true))
    c = OOT.initialize_oot(; geometry=:transverse, atom_count=N, detuning=DET, total_steps=2000,
        auxiliary_photon_scattering=aux, metastable_repumping=aux, clock_repumping=aux)
    r = OOT.simulate(c; initial_positions=starts, rng=Xoshiro(40300), parallel=true, remove_shelved=aux)
    s = OOT.containment_summary(r); cl = s.sustained_cloud
    extra = ""
    if aux
        st = r.auxiliary_photon_stats; tot(f) = sum(getproperty.(st,f))
        extra = @sprintf(" | aux events %d →³P₀ %d →³P₂ %d repumped %d", tot(:events), tot(:shelved_p0), tot(:shelved_p2), sum(length, r.repumping_times))
    end
    @printf("%-36s | 1539.1 nm 18.7 mW bare %+.0f kHz | sustained %2d/%d escaped %2d lost %2d | T %s µK rms %s µm%s\n",
        label, DET/1e3, s.sustained, N, count(r.escaped), count(r.lost),
        isnothing(cl) ? "–" : @sprintf("%.1f",1e6cl.kinetic_temperature), isnothing(cl) ? "–" : @sprintf("%.1f",1e6cl.rms_position), extra)
end
