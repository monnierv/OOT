include(joinpath(@__DIR__,"..","..","OOTDisplacedVisualizer.jl"))
import .OOTDisplacedVisualizer as V
using LinearAlgebra, Statistics, Printf, TOML
const O = V.OOT
const P = V.P
const BASE = V.model()
const NOMINAL = O.initialize_oot(;geometry=:transverse)
const AX = V.AXES
const DX = 0.1e-6
const DV = 2e-4
const ORIGIN = (0.,0.,0.)
const SIGNS = vec(collect(Iterators.product((-1,1),(-1,1),(-1,1))))
const INITIAL_HELICITIES = ntuple(i->NOMINAL.molasses_lasers[2i-1].polarization===O.RIGHT_CIRCULAR ? 1 : -1,3)
BLAS.set_num_threads(1)

function rotate(vector,axis,a)
    return cos(a).*vector.+sin(a).*cross(axis,vector).+(1-cos(a))*dot(axis,vector).*axis
end

function geometry(;roll=0.,tilt=0.,pattern=(1.,1.,1.),pitch=0.,helicities=(1,1,1))
    axes = map(1:3) do i
        a = BASE.axes[i]
        b = rotate(a.k,a.u,deg2rad(pitch*pattern[i]))
        u = rotate(a.u,b,deg2rad(tilt*pattern[i]))
        k = rotate(b,collect(AX[1]),deg2rad(roll))
        u = rotate(u,collect(AX[1]),deg2rad(roll))
        @assert abs(dot(u,k))<1e-14
        (;k,u,v=cross(k,u))
    end
    merge(BASE,(;axes,helicities))
end

function cooling(detuning,helicities)
    lasers = ntuple(6) do i
        old = NOMINAL.molasses_lasers[i]
        helicity = helicities[old.axis]*old.direction
        O.LaserParams(O.resonance+detuning,old.intensity,old.direction,
            helicity==1 ? O.RIGHT_CIRCULAR : O.LEFT_CIRCULAR;
            axis=old.axis,waist=old.waist,propagation_axis=old.propagation_axis)
    end
    O.with_lasers(NOMINAL,lasers)
end

force(m,c,r,v=ORIGIN) = collect(V.stationary_force(m,c,Tuple(r),Tuple(v)))
scalar_difference(m) = V.sample(m,ORIGIN,:displaced,2).scalar_Hz-V.sample(m,ORIGIN,:displaced,1).scalar_Hz
gradient(m,c,r) = hcat([(force(m,c,r.+DX.*a)-force(m,c,r.-DX.*a))/(2DX) for a in AX]...)
damping(m,c,r) = -hcat([(force(m,c,r,DV.*a)-force(m,c,r,-DV.*a))/(2DV) for a in AX]...)

function equilibrium(m,c)
    r = zeros(3)
    for _ in 1:12
        f=force(m,c,r)
        norm(f)<1e-29 && return r
        J=gradient(m,c,r)
        minimum(svdvals(J))>1e-22 || return nothing
        step=J\f
        norm(step)>25e-6 && (step .*= 25e-6/norm(step))
        r .-= step
        norm(r)>80e-6 && return nothing
    end
    norm(force(m,c,r))<1e-28 ? r : nothing
end

function assess(m,c)
    r=equilibrium(m,c)
    isnothing(r) && return nothing
    K=-gradient(m,c,r)
    D=damping(m,c,r)
    mass=c.mass
    dynamics=[zeros(3,3) Matrix{Float64}(I,3,3); -K/mass -D/mass]
    growth=maximum(real,eigvals(dynamics))
    return (;r,K,D,growth,stiffness=eigvals(Symmetric((K+K')/2)),
            damping=eigvals(Symmetric((D+D')/2)),residual=norm(force(m,c,r)))
end

const DIRECTIONS = vcat([collect(s.*a) for a in AX for s in (-1,1)],
                       [collect(s)./sqrt(3) for s in SIGNS])

function region(m,c,r;radii=(25.,50.,75.,100.,125.,150.))
    result = map(radii) do μ
        f=[dot(n,force(m,c,r+μ*1e-6*n)) for n in DIRECTIONS]
        (;radius_um=μ,inward=count(<(0),f)/length(f),minimum_restoring=-maximum(f))
    end
    result
end

function report_dict(m,c,d)
    rows(a)=map(collect,eachrow(a))
    G=V.analytic_gradient(m,2)
    each_pair=[V.sample(m,ORIGIN,:displaced,2;pair_ids=i:i) for i in 1:3]
    return Dict("bare_detuning_Hz"=>first(c.molasses_lasers).frequency-O.resonance,
        "scalar_center_detuning_Hz"=>first(c.molasses_lasers).frequency-O.resonance-scalar_difference(m),
        "equilibrium_um"=>1e6.*d.r,"residual_force_N"=>d.residual,
        "stiffness_N_per_m"=>rows(d.K),"damping_kg_per_s"=>rows(d.D),
        "principal_stiffness_N_per_m"=>d.stiffness,"principal_damping_kg_per_s"=>d.damping,
        "max_real_mechanical_eigenvalue_per_s"=>d.growth,"gradient_T_per_m"=>rows(G),
        "gradient_singular_T_per_m"=>svdvals(G),"pair_gradient_T_per_m"=>[rows(p.G) for p in each_pair],
        "pair_center_field_T"=>[p.B for p in each_pair],"aux_helicities"=>collect(m.helicities),
        "cooling_helicities"=>[c.molasses_lasers[2i-1].polarization===O.RIGHT_CIRCULAR ? 1 : -1 for i in 1:3],
        "bisectors"=>[a.k for a in m.axes],"displacements"=>[a.u for a in m.axes],
        "region"=>[Dict(string(k)=>v for (k,v) in pairs(x)) for x in region(m,c,d.r)])
end

function candidates()
    tuple_list = [(0.,0.,0.,(1.,1.,1.)),(30.,0.,0.,(1.,1.,1.)),(60.,0.,0.,(1.,1.,1.)),
                  (90.,0.,0.,(1.,1.,1.))]
    for pattern in ((1.,1.,1.),(1.,-1.,1.))
        append!(tuple_list,[(roll,tilt,pitch,pattern) for roll in (0.,30.) for (tilt,pitch) in
            ((-25.,0.),(25.,0.),(0.,-20.),(0.,20.),(-15.,20.),(15.,-20.))])
    end
    for pattern in ((1.,-1.,0.),(1.,1.,-2.),(0.,1.,-1.))
        append!(tuple_list,[(roll,tilt,pitch,pattern) for roll in (0.,30.) for (tilt,pitch) in
            ((0.,-20.),(0.,20.),(-20.,0.),(20.,0.),(15.,15.),(-15.,-15.))])
    end
    # Global auxiliary reversal and single-pair flips, crossed with all
    # cooling helicities in the original and rotated candidates.
    auxsets=((1,1,1),(-1,-1,-1),(-1,1,1),(1,-1,1),(1,1,-1))
    [(;roll,tilt,pitch,pattern,helicities) for (roll,tilt,pitch,pattern) in tuple_list for helicities in auxsets]
end

function scan()
    specs = candidates()
    results = Vector{Vector{NamedTuple}}(undef,length(specs))
    Threads.@threads for i in eachindex(specs)
        spec=specs[i]
        m=geometry(;spec...)
        local_results=NamedTuple[]
        for target in (-130e3,-200e3,-300e3), helicity in SIGNS
            c=cooling(target+scalar_difference(m),helicity)
            J=-gradient(m,c,ORIGIN)
            all(>(0.),diag(J)) || continue
            d=assess(m,c)
            isnothing(d) && continue
            d.growth<0 && minimum(d.stiffness)>0 && minimum(d.damping)>0 || continue
            envelope=region(m,c,d.r;radii=(25.,50.,75.,100.,125.,150.,175.,200.,250.))
            isotropy=minimum(d.stiffness)/maximum(d.stiffness)
            spatial=mean(x->x.inward,envelope)
            worst_z=min(-force(m,c,d.r+75e-6*[0,0,1])[3],force(m,c,d.r-75e-6*[0,0,1])[3])
            circulation=norm(d.K-d.K')/norm(d.K+d.K')
            outer_floor=mean(e->e.minimum_restoring,envelope[6:8])
            score=spatial+.25isotropy+.10tanh(worst_z/5e-23)+.15tanh(outer_floor/2e-23)-.18circulation
            push!(local_results,(;score,spatial,isotropy,worst_z,circulation,outer_floor,spec,target,helicity,m,c,d))
        end
        results[i]=local_results
    end
    return sort!(reduce(vcat,results);by=x->-x.score)
end

function main()
    original=geometry()
    baseline=assess(original,NOMINAL)
    ranked=scan()
    isempty(ranked) && error("No stable candidates")
    original_tuned=first(filter(x->x.spec.roll==x.spec.pitch==x.spec.tilt==0 &&
                                  x.spec.helicities==(1,1,1),ranked))
    best=first(filter(x->x.spec.roll!=0 || x.spec.pitch!=0 || x.spec.tilt!=0,ranked))
    tilted=first(filter(x->(x.spec.pitch!=0 || x.spec.tilt!=0) && x.spec.helicities==(1,1,1),ranked))
    records=Dict{String,Any}("original"=>report_dict(original,NOMINAL,baseline),
                 "retuned_original"=>report_dict(original_tuned.m,original_tuned.c,original_tuned.d),
                 "improved"=>report_dict(best.m,best.c,best.d),
                 "tilted_candidate"=>report_dict(tilted.m,tilted.c,tilted.d))
    records["improved"]["geometry_parameters"]=Dict(string(k)=>v isa Tuple ? collect(v) : v
                                                     for (k,v) in pairs(best.spec))
    records["tilted_candidate"]["geometry_parameters"]=Dict(string(k)=>v isa Tuple ? collect(v) : v
                                                             for (k,v) in pairs(tilted.spec))
    records["tested_geometry_helicity_sets"]=length(candidates())
    records["stable_candidates"]=length(ranked)
    open(io->TOML.print(io,records;sorted=true),joinpath(@__DIR__,"diagnostics.toml"),"w")
    open(joinpath(@__DIR__,"ranked.csv"),"w") do io
        println(io,"score,inward_fraction,isotropy,circulation,outer_floor_N,weakest_z_at_75um_N,roll_deg,displacement_rotation_deg,bisector_rotation_deg,pattern,aux_helicities,cooling_helicities,center_scalar_detuning_Hz,growth_per_s")
        for x in ranked
            println(io,join((x.score,x.spatial,x.isotropy,x.circulation,x.outer_floor,x.worst_z,x.spec.roll,x.spec.tilt,x.spec.pitch,
                join(x.spec.pattern,'/'),join(x.spec.helicities,'/'),join(x.helicity,'/'),x.target,x.d.growth),','))
        end
    end
    println("Original ",records["original"])
    println("Retuned original ",records["retuned_original"])
    println("Improved ",records["improved"])
end

abspath(PROGRAM_FILE)==(@__FILE__) && main()
