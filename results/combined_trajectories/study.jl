include(joinpath(@__DIR__,"..","..","OOT.jl"))
using .OOT, LinearAlgebra, Random, Statistics, Serialization, Printf

const SEED_POSITIONS=41072
const SEED_TRAJECTORIES=19284
const ATOMS=100
const DT=10e-6
const STEPS=10_000
const ESCAPE=1e-3
const AXES3=ntuple(k->ntuple(i->Float64(i==k),3),3)
const DIRECTIONS=[Tuple(normalize(Float64[x,y,z])) for x in -1:1,y in -1:1,z in -1:1 if (x,y,z)!=(0,0,0)]
const U=OOT.OOTPhysics.to_cooling_frame((1.,0.,0.))
const V=OOT.OOTPhysics.to_cooling_frame((0.,1.,1.))./sqrt(2)
BLAS.set_num_threads(1)

function config(test,angled_mW,displaced_mW,detuning_kHz)
    geometry=test==:retention && iszero(displaced_mW) ? :transverse : :combined
    c=OOT.initialize_oot(;geometry,atom_count=ATOMS,total_steps=STEPS,time_step=DT,
        record_interval=10,initial_temperature=10e-6,auxiliary_power=angled_mW/1000,
        auxiliary_waist=100e-6,displaced_power=displaced_mW/1000,displaced_waist=500e-6,
        displaced_separation=200e-6,detuning=1000detuning_kHz,escape_distance=ESCAPE,
        auxiliary_waist_cutoff=false,gravity=test==:capture ? (0.,0.,-9.81) : (0.,0.,0.))
    @assert length(OOT.displaced_responses(c.trap.pair_responses))==(displaced_mW>0 ? 6 : 0)
    @assert isapprox(sum(p->sum(p.beam.powers),c.trap.pairs),angled_mW/1000;atol=1e-15)
    return c
end

function force(c,r,v=(0.,0.,0.);conservative=true)
    stat=OOT.dressed_stationary(c,r,v)
    !conservative && return stat.force
    derivatives=OOT.stark_derivatives(r,c.trap)
    gravity=c.mass.*OOT.gravity_vector(c)
    ntuple(k->stat.force[k]+gravity[k]-OOT.OOTPhysics.HBAR*
        sum(real(tr(ρ*d)) for (ρ,d) in zip(stat.densities,derivatives[k])),3)
end

function stability(c)
    r=(0.,0.,0.)
    dr=0.25e-6
    dv=0.001
    J=hcat([collect((force(c,r.+dr.*a).-force(c,r.-dr.*a))./(2dr)) for a in AXES3]...)
    D=-hcat([collect((force(c,r,dv.*a).-force(c,r,-dv.*a))./(2dv)) for a in AXES3]...)
    mode=maximum(real,eigvals([zeros(3,3) Matrix{Float64}(I,3,3); J/c.mass -D/c.mass]))
    return (;stiffness=eigmin(Symmetric(-J)),damping=eigmin(Symmetric(D)),mode)
end

function scalar_shift_kHz(c)
    H=OOT.local_stark_hamiltonians((0.,0.,0.),c.trap)
    real(tr(H[2])/4-tr(H[1])/2)/(2π*1000)
end

function scan(test,control)
    params=if test===:capture
        [(a,d,δ) for a in (control ? (0.,) : (2.575,5.15,10.3,15.45)),
            d in (103.,206.,309.), δ in -950.:50.:-250.]
    else
        [(a,d,δ) for a in (38.625,51.5,64.375),
            d in (control ? (0.,) : (103.,206.,309.)), δ in (-90.,-130.,-180.,-230.)]
    end
    candidates=vec(params)
    scores=Vector{NamedTuple}(undef,length(candidates))
    Threads.@threads for i in eachindex(candidates)
        a,d,δ=candidates[i]
        bare=test===:capture ? δ : δ+scalar_shift_kHz(config(test,a,d,δ))
        c=config(test,a,d,bare)
        radii=test===:capture ? (40e-6,100e-6,175e-6,250e-6,300e-6,350e-6) :
                              (10e-6,20e-6,30e-6,37e-6)
        radial=[-dot(force(c,r.*dir),dir) for r in radii for dir in DIRECTIONS]
        if test===:capture
            inner=radial[1:2length(DIRECTIONS)]
            outer=radial[2length(DIRECTIONS)+1:end]
            score=quantile(outer,.15)+0.25quantile(inner,.15)
            scores[i]=(;a,d,bare,score,inward=mean(radial.>0),stiffness=NaN,damping=NaN,mode=NaN)
        else
            s=stability(c)
            score=s.stiffness>0 && s.damping>0 && s.mode<0 ? quantile(radial,.15) : -Inf
            scores[i]=(;a,d,bare,score,inward=mean(radial.>0),s...)
        end
    end
    best=argmax(p->p.score,scores)
    isfinite(best.score) || error("no stable candidate in $test")
    return best,scores
end

function load_positions(test)
    rng=Xoshiro(SEED_POSITIONS)
    lo,hi=test===:capture ? (250e-6,350e-6) : (0.,30e-6)
    [Tuple(normalize(randn(rng,3)).*cbrt(lo^3+rand(rng)*(hi^3-lo^3))) for _ in 1:ATOMS]
end

function run_case(test,control)
    name=string(test,control ? "_control" : "_combined")
    path=joinpath(@__DIR__,name*".jls")
    isfile(path) && return deserialize(path).config
    best,scores=scan(test,control)
    open(joinpath(@__DIR__,name*"_stationary.csv"),"w") do io
        println(io,join(keys(best),','))
        foreach(p->println(io,join(values(p),',')),scores)
    end
    c=config(test,best.a,best.d,best.bare)
    println(name," selected ",best); flush(stdout)
    last=Ref(-1000)
    result=OOT.simulate(c;initial_positions=load_positions(test),rng=Xoshiro(SEED_TRAJECTORIES),
        parallel=true,progress=(n,t)->begin
            if n>=last[]+1000 || n==t
                println(name," ",n,"/",t); flush(stdout); last[]=n
            end
        end)
    settings=(;geometry=c.geometry,atom_count=c.atom_count,mass=c.mass,
        initial_temperature=c.initial_temperature,time_step=c.time_step,total_steps=c.total_steps,
        record_interval=c.record_interval,escape_distance=c.escape_distance,gravity=c.gravity)
    raw=(;result=merge(result,(;config=settings)),config=best,seed_positions=SEED_POSITIONS,seed_trajectories=SEED_TRAJECTORIES,
        threads=Threads.nthreads(),region_um=test===:capture ? 40. : 1e6OOT.well_half_width(c),
        scalar_shift_kHz=scalar_shift_kHz(c))
    serialize(path,raw)
    return best
end

function export_map(test,control,best)
    name=string(test,control ? "_control" : "_combined")
    path=joinpath(@__DIR__,name*"_force.csv")
    isfile(path) && return
    c=config(test,best.a,best.d,best.bare)
    xy=range(-500.,500.;length=201)
    field=Matrix{NTuple{2,Float64}}(undef,length(xy),length(xy))
    Threads.@threads for j in eachindex(xy)
        for i in eachindex(xy)
            r=1e-6.*(xy[i].*U.+xy[j].*V)
            f=force(c,r;conservative=false)
            field[i,j]=(dot(f,U),dot(f,V))
        end
    end
    open(path,"w") do io
        println(io,"u_um,v_um,Fu_N,Fv_N")
        for j in eachindex(xy),i in eachindex(xy)
            println(io,join((xy[i],xy[j],field[i,j]...),','))
        end
    end
end

if abspath(PROGRAM_FILE)==@__FILE__
    cases=isempty(ARGS) ? (:capture,:retention) : Tuple(Symbol.(ARGS))
    selected=[(test,control,run_case(test,control)) for test in cases for control in (false,true)]
    foreach(args->export_map(args...),selected)
end
