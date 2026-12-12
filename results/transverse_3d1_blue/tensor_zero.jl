# Transverse OOT 1.02 GHz blue of 3P1 -> (6s5d)3D1 F'=1/2, where the 3P1(F=3/2)
# tensor polarizability vanishes. The middle pair (+100 MHz) sits on αT = 0.
# Power is set for the same vector light shift as 51.5 mW at 1479.734 nm.
include(joinpath(@__DIR__, "..", "..", "OOT.jl"))
using .OOT, Random, LinearAlgebra, Printf
BLAS.set_num_threads(1)
const N = parse(Int, get(ENV, "OOT_ATOMS", "20"))
const STEPS = parse(Int, get(ENV, "OOT_STEPS", "5000"))
const PE = OOT.PolarizabilityExplorer
const C = OOT.OOTPhysics.C0
const LAMBDA_T0 = 1539.144484e-9
const LAMBDA_NOMINAL = C/(C/LAMBDA_T0 - OOT.OOTPhysics.PAIR_OFFSETS_HZ[2])
const POWER = OOT.TRANSVERSE_POWER*PE.polarizabilities(OOT.COOLING_VECTOR_TENSOR_MODEL,1479.734).vector/
              PE.polarizabilities(OOT.COOLING_VECTOR_TENSOR_MODEL,1e9LAMBDA_T0).vector
starts = OOT.central_load_positions(Xoshiro(30210), N, 30e-6)
function run(label; λ=LAMBDA_NOMINAL, power=POWER, detuning, aux=false, p2=false, p0=false)
    c = OOT.initialize_oot(; geometry=:transverse, atom_count=N, auxiliary_wavelength=λ,
        auxiliary_power=power, detuning, total_steps=STEPS, record_interval=10,
        auxiliary_photon_scattering=aux, metastable_repumping=p2, clock_repumping=p0)
    r = OOT.simulate(c; initial_positions=starts, rng=Xoshiro(40300), parallel=true, remove_shelved=aux)
    s = OOT.containment_summary(r)
    cl = s.sustained_cloud
    st = r.auxiliary_photon_stats
    tot(f) = sum(getproperty.(st, f))
    exposure = sum(r.active_steps)*c.time_step
    @printf("%-40s | cell %2d/%d escaped %2d lost %2d | T %5s µK rms %5s µm | aux %3d (%.3g s⁻¹) →³P₀ %3d →³P₂ %2d repumped %3d\n",
        label, s.sustained, N, count(r.escaped), count(r.lost),
        isnothing(cl) ? "–" : @sprintf("%.1f",1e6cl.kinetic_temperature), isnothing(cl) ? "–" : @sprintf("%.1f",1e6cl.rms_position),
        tot(:events), tot(:events)/exposure, tot(:shelved_p0), tot(:shelved_p2), sum(length,r.repumping_times))
end
@printf("nominal λ %.6f nm, power %.3f mW\n", 1e9LAMBDA_NOMINAL, 1e3POWER)
# Centre steady-state leakage rates at +350 kHz.
c0 = OOT.initialize_oot(; geometry=:transverse, atom_count=1, auxiliary_wavelength=LAMBDA_NOMINAL,
    auxiliary_power=POWER, detuning=350e3, auxiliary_photon_scattering=true)
ρe = OOT.dressed_stationary(c0,(0.,0.,0.),(0.,0.,0.)).densities[2]
W(w) = real(tr(ρe*OOT.auxiliary_scattering_operator(c0.auxiliary_loss,OOT.auxiliary_sources(c0.trap),(0.,0.,0.);weight=w)))
@printf("centre: excited %.3f | aux %.3g s⁻¹ | →³P₀ %.3g s⁻¹ | →³P₂ %.3g s⁻¹\n", real(tr(ρe)), W(b->1.), W(b->b.branches[1]), W(b->b.branches[3]))
run("1479.734 nm control"; λ=nothing, power=OOT.TRANSVERSE_POWER, detuning=OOT.TRANSVERSE_DETUNING)
for d in (300e3,350e3,400e3)
    run("αT=0, +$(round(Int,d/1e3)) kHz, no aux scattering"; detuning=d)
end
for d in (250e3,300e3)
    run("αT=0, +$(round(Int,d/1e3)) kHz, aux, no repumpers"; detuning=d, aux=true)
    run("αT=0, +$(round(Int,d/1e3)) kHz, aux, ³P₂+³P₀ repumpers"; detuning=d, aux=true, p2=true, p0=true)
end
