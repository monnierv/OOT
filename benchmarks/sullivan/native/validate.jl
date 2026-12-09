include("run.jl")

function validate()
    p=(50e-6,-100e-6,75e-6)
    full=Field.optics()
    active=Field.optics(;power=8.)
    modes=Tuple(map(prepared_mode,full.modes))
    quads=ntuple(i->Tuple(map(prepared_mode,active.modes[4i-3:4i])),4)
    r=profile(modes,p)
    profiles=ntuple(i->profile(quads[i],p;duty=.25),4)
    @assert isapprox(sum(q.H for q in profiles),r.H;rtol=1e-14)
    @assert isapprox(sum(q.g for q in profiles),r.g;rtol=1e-14)
    @assert all(isapprox(r.H,r.H') for r in profiles)
    h=1e-8
    error=map(1:3) do i
        d=ntuple(j->i==j ? h : 0.,3)
        numerical=(profile(modes,p.+d).H-profile(modes,p.-d).H)/(2h)
        norm(numerical-r.derivatives[i])/norm(r.derivatives[i])
    end
    @assert maximum(error)<1e-5
    open(joinpath(@__DIR__,"validation.txt"),"w") do io
        println(io,"Optical Hamiltonian equality of static field and mean of four switched quads verified")
        println(io,"Analytic versus finite-difference Hamiltonian derivative relative errors: ",error)
        for m in modes[1:2]
            println(io,"Wavelength nm ",m.mode.beam.wavelength*1e9," scalar/vector/tensor SI ",m.α)
        end
        println(io,"Three-manifold atom mass kg ",Shared.MASS)
        println(io,"Physical central gradient T/m ",diag(Field.analytical_gradient(full)))
        println(io,"Mot absorption and recoil use 399 nm linewidth rad/s ",Shared.Γ)
    end
    # Matched diagnostic subsets for finite steps and the rapid-switch limit.
    for (τ,step,average) in ((1/Γs,1e-5,true),(1/Γs,1e-5,false),
                             (1000/Γs,1e-5,false),(1000/Γs,5e-6,false))
        run(τ;atoms=16,duration=.001,step,average)
    end
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    validate()
end
