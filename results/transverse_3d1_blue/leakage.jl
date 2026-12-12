# Auxiliary-photon leakage to ³P₀ and ³P₂ through (6s5d)³D₁ and ³D₂, with
# optional repumpers for each dark manifold. 20 atoms, 50 ms, no noise.
include(joinpath(@__DIR__, "..", "..", "OOT.jl"))
using .OOT, Random, LinearAlgebra, Printf
BLAS.set_num_threads(1)
const N = parse(Int, get(ENV, "OOT_ATOMS", "20"))
const STEPS = parse(Int, get(ENV, "OOT_STEPS", "5000"))
const LAMBDA_3D1 = 1538.976907e-9
points = [("1479.734 nm, 51.5 mW, -882 kHz", nothing, OOT.TRANSVERSE_DETUNING, OOT.TRANSVERSE_POWER),
          ("1538.977 nm, 20.6 mW, +69 kHz", LAMBDA_3D1, 69e3, 0.4OOT.TRANSVERSE_POWER)]
repump_options = [("no repumpers", false, false), ("³P₂ only", true, false),
                  ("³P₀ only", false, true), ("³P₂ + ³P₀", true, true)]
starts = OOT.central_load_positions(Xoshiro(30210), N, 30e-6)
for (name, λ, detuning, power) in points
    c0 = OOT.initialize_oot(; geometry=:transverse, atom_count=1, auxiliary_wavelength=λ,
        auxiliary_power=power, detuning, auxiliary_photon_scattering=true)
    # Steady-state rates at the trap centre: Tr(ρₑ W) with ρₑ the excited block.
    r0 = (0.,0.,0.)
    ρe = OOT.dressed_stationary(c0, r0, r0).densities[2]
    src = OOT.auxiliary_sources(c0.trap)
    W(w) = OOT.auxiliary_scattering_operator(c0.auxiliary_loss, src, r0; weight=w)
    rate(w) = real(tr(ρe * W(w)))
    @printf("\n== %s ==\ncentre steady state: excited %.3f | aux scattering %.3g s⁻¹ | → ³P₀ %.3g s⁻¹ | → ³P₂ %.3g s⁻¹ | via ³D₁ %.0f %%\n",
        name, real(tr(ρe)), rate(b->1.0), rate(b->b.branches[1]), rate(b->b.branches[3]),
        100rate(b->b.manifold==6 ? 1.0 : 0.0)/rate(b->1.0))
    for (label, p2, p0) in repump_options
        c = OOT.initialize_oot(; geometry=:transverse, atom_count=N, auxiliary_wavelength=λ,
            auxiliary_power=power, detuning, total_steps=STEPS, record_interval=10,
            auxiliary_photon_scattering=true, metastable_repumping=p2, clock_repumping=p0)
        r = OOT.simulate(c; initial_positions=starts, rng=Xoshiro(40300), parallel=true, remove_shelved=true)
        s = OOT.containment_summary(r)
        st = r.auxiliary_photon_stats
        exposure = sum(r.active_steps)*c.time_step
        tot(f) = sum(getproperty.(st, f))
        cl = s.sustained_cloud
        @printf("%-13s | cell %2d/%d escaped %2d lost %2d | aux events %3d (%.3g s⁻¹) | →³P₀ %2d →³P₂ %2d | repumped %2d | P0 dwell %.1f µs P2 dwell %.1f µs | T %s µK rms %s µm\n",
            label, s.sustained, N, count(r.escaped), count(r.lost), tot(:events), tot(:events)/exposure,
            tot(:shelved_p0), tot(:shelved_p2), sum(length, r.repumping_times), 1e6tot(:p0_dwell), 1e6tot(:p2_dwell),
            isnothing(cl) ? "–" : @sprintf("%.1f", 1e6cl.kinetic_temperature),
            isnothing(cl) ? "–" : @sprintf("%.1f", 1e6cl.rms_position))
    end
end
