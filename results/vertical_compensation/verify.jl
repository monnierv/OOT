include("scan.jl")
for axis in 1:3
    g=ntuple(i->i==axis ? -9.81 : 0.,3)
    c=setup(2.,-710.;d=309.,n=2,duration=2e-5,gravity=g)
    q=setup(2.,-710.;d=309.,n=2,duration=2e-5,gravity=g,imbalance=.1)
    @assert isapprox(sum(b->b.intensity*b.waist^2,c.molasses_lasers),
                     sum(b->b.intensity*b.waist^2,q.molasses_lasers);rtol=1e-14)
    for (a,b) in zip(c.molasses_lasers,q.molasses_lasers)
        @assert a.polarization==b.polarization && a.propagation_axis==b.propagation_axis
        @assert isapprox(b.intensity/a.intensity,1+(a.axis==axis ? .1a.direction : 0.))
    end
    @assert q.molasses_lasers==imbalance_config(c,.1,-710.).molasses_lasers || axis!=3
    if axis==3
        p=prepared_point(q,(100e-6,0.,-80e-6))
        @assert isapprox(collect(evaluate(q,p).sc),collect(stationary(q,p.r));rtol=1e-12)
        @assert OOT.simulate(q;initial_positions=[(0.,0.,0.),(5e-6,0.,0.)]).steps_completed==2
    end
end
println("Three gravity directions, total beam power, helicities, cached force and auxiliary-enabled trajectories verified.")
