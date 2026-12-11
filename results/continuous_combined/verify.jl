include("trajectories.jl")
c=setup(8.,-750.;n=2,duration=2e-5)
trap=c.trap
displaced=OOT.displaced_responses(trap.pair_responses)
sources=OOT.auxiliary_sources(trap)
@assert length(sources)==9 && length(displaced)==6
for x in ((0.,0.,0.),(120e-6,30e-6,-40e-6),(250e-6,0.,120e-6))
    full=OOT.auxiliary_scattering_operator(c.auxiliary_loss,sources,x)
    angle=OOT.auxiliary_scattering_operator(c.auxiliary_loss,trap.pairs,x)
    beam=OOT.auxiliary_scattering_operator(c.auxiliary_loss,displaced,x)
    @assert isapprox(full,angle+beam;rtol=1e-13)
    @assert eigmin(full)>=0
end
for b in displaced
    omega,pol=OOT.auxiliary_light(b,b.offset.*b.u)
    @assert omega==b.omega && isapprox(sum(abs2,pol),b.peak;rtol=1e-13)
    @assert OOT.auxiliary_recoil_axis(b)==(b.k,true)
end
rng=Xoshiro(16)
psi=OOT.lab_spinor(3)
event=OOT.auxiliary_decay_event(rng,c.auxiliary_loss,displaced,(0.,0.,0.),psi)
@assert all(isfinite,event.incoming_recoil) && all(isfinite,event.outgoing_recoil)
@assert OOT.simulate(c;rng,parallel=true).steps_completed==2
println("Full rate equals coherent angled-pair rate plus the six incoherent displaced rates at three test positions.")
println("Displaced beam polarization normalization, photon recoil and two-step trajectory checks passed.")
