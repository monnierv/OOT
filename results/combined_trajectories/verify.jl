include(joinpath(@__DIR__,"..","..","OOTDisplacedVisualizer.jl"))
using LinearAlgebra
const V=OOTDisplacedVisualizer
const O=V.OOT
a=V.model(;power=51.5e-3,waist=100e-6)
d=merge(V.model(;power=.206,waist=500e-6,separation=200e-6),(;helicities=(-1,-1,-1)))
c=O.initialize_oot(;geometry=:combined,auxiliary_power=.0515,displaced_power=.206,detuning=-3248.2e3)
@assert length(O.displaced_responses(c.trap.pair_responses))==6
@assert ntuple(i->c.molasses_lasers[2i-1].polarization,3)==(O.RIGHT_CIRCULAR,O.LEFT_CIRCULAR,O.LEFT_CIRCULAR)
@assert V.combined_beat_spacing(d,a)>=4.99e6
for r in ((0.,0.,0.),(1e-5,-2e-5,3e-5),(250e-6,50e-6,-100e-6))
    expected=V.displaced_hamiltonians(d,r) .+ collect(O.transverse_hamiltonians(a.pairs,a.alpha,r,true))
    actual=O.local_stark_hamiltonians(r,c.trap)
    @assert all(isapprox(x,y;rtol=1e-10,atol=1e-8) for (x,y) in zip(expected,actual))
    ref=V.stationary_force(d,c,r;angled=a)
    force=O.dressed_stationary(c,r,(0.,0.,0.)).force
    @assert norm(ref.-force)<1e-29
end
for geometry in (:longitudinal,:transverse)
    config=O.initialize_oot(;geometry,atom_count=1,total_steps=1)
    @assert isempty(O.displaced_responses(config.trap.pair_responses))
    @assert O.simulate(config;initial_positions=[(0.,0.,0.)]).steps_completed==1
end
println("Combined Hamiltonians and stationary forces match the displaced visualizer at all three test positions. Both original trajectory configurations pass smoke tests.")
