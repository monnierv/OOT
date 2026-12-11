include("../combined_trajectories/study.jl")
const POWERS=(0.,2.,4.,6.,8.,10.,11.54,14.,18.)
const RADII=(20.,40.,100.,175.,250.,300.,350.)
const DV=.01
const DR=.25e-6
const LABELS=("power_mW","bare_kHz","refined","effective_kHz","resolved","radius_um",
    "min_stiffness_N_m","min_damping_kg_s","max_mode_per_s","outer_median_N",
    "outer_min_N","outer_inward","outer_joint","inner_joint",
    (string("r",r,"_",s) for r in Int.(RADII) for s in ("median_N","min_N","inward","joint"))...)

function setup(a,b;d=206.,waist=120e-6,n=100,duration=.2,aux=true,gravity=(0.,0.,-9.81),geometry=:combined,imbalance=0.)
    OOT.initialize_oot(;geometry,atom_count=n,total_steps=round(Int,duration/DT),
        time_step=DT,record_interval=10,initial_temperature=10e-6,auxiliary_power=a*1e-3,
        auxiliary_waist=waist,displaced_power=d*1e-3,displaced_waist=500e-6,
        displaced_separation=200e-6,detuning=1000b,escape_distance=ESCAPE,
        auxiliary_waist_cutoff=false,gravity,vertical_cooling_imbalance=imbalance,auxiliary_photon_scattering=aux)
end

stationary(c,r,v=(0.,0.,0.))=OOT.dressed_stationary(c,r,v).force
function force_jacobian(f,r)
    hcat([collect((f(r.+DR.*a).-f(r.-DR.*a))./(2DR)) for a in AXES3]...)
end
function mechanics(f,r)
    K=-force_jacobian(f,r)
    D=-hcat([collect((f(r,DV.*a).-f(r,-DV.*a))./(2DV)) for a in AXES3]...)
    modes=eigvals([zeros(3,3) Matrix{Float64}(I,3,3); -K/OOT.default_mass -D/OOT.default_mass])
    return (;K,D,modes)
end
function root_near(f,start;radius=400e-6,center=start)
    r=start
    for _ in 1:14
        y=collect(f(r))
        norm(y)<1e-28 && return r,true
        J=force_jacobian(f,r)
        minimum(svdvals(J))>1e-23 || break
        step=J\y
        norm(step)>20e-6 && (step.*=20e-6/norm(step))
        r=Tuple(collect(r).-step)
        norm(r.-center)>radius && break
    end
    return r,false
end

function evaluate_scan(point)
    a,b,refined=point
    c=setup(a,b;aux=false)
    f(r,v=(0.,0.,0.))=force(c,r,v)
    r,resolved=root_near(f,(0.,0.,0.);radius=40e-6)
    resolved || (r=(0.,0.,0.))
    m=mechanics(f,r)
    shells=map(RADII) do radius
        map(DIRECTIONS) do dir
            x=radius*1e-6.*dir
            inward=-dot(stationary(c,x),dir)
            damp=-dot(stationary(c,x,DV.*dir).-stationary(c,x,-DV.*dir),dir)/(2DV)
            inward,damp
        end
    end
    metrics(vals)=(median(first.(vals)),minimum(first.(vals)),
                   mean(p->p[1]>0,vals),mean(p->p[1]>0 && p[2]>0,vals))
    outer=metrics(vcat(shells[5:end]...))
    inner=metrics(vcat(shells[1:2]...))
    row=(a,b,refined,b-scalar_shift_kHz(c),resolved,1e6norm(r),
         eigmin(Symmetric(m.K)),eigmin(Symmetric(m.D)),maximum(real,m.modes),outer...,inner[4],
         Iterators.flatten(metrics.(shells))...)
    return (;row,r,m)
end

function scan_points(points)
    results=Vector{NamedTuple}(undef,length(points))
    Threads.@threads for i in eachindex(points)
        results[i]=evaluate_scan(points[i])
    end
    return results
end

function write_mechanics(scan)
    open(joinpath(@__DIR__,"central_mechanics.csv"),"w") do io
        columns=("angled_power_mW","bare_kHz","equilibrium_resolved","x_um","y_um","z_um",
            ("K_$(i)$(j)_N_m" for j in 1:3 for i in 1:3)...,
            ("D_$(i)$(j)_kg_s" for j in 1:3 for i in 1:3)...,
            ("mode_$(i)_$(part)_per_s" for part in ("real","imag") for i in 1:6)...)
        println(io,join(columns,','))
        for q in scan
            vals=(q.row[1:2]...,Int(q.row[5]),(1e6.*q.r)...,vec(q.m.K)...,vec(q.m.D)...,
                real.(q.m.modes)...,imag.(q.m.modes)...)
            println(io,join(vals,','))
        end
    end
end

function do_scan()
    coarse=scan_points([(a,b,false) for a in POWERS for b in -1200.:25.:-400.])
    # Select across angled powers with a stiff, stable core and broad inward force.
    viable(d)=d.row[5] && d.row[9]<0 && d.row[7]>0 && d.row[8]>0
    function score(d)
        r=d.row
        return r[13]*r[14]*max(r[10],0.)*sqrt(max(r[7],0.))
    end
    seeds=map(POWERS) do a
        at=filter(d->d.row[1]==a && viable(d),coarse)
        isempty(at) ? nothing : argmax(score,at)
    end
    refined=unique([(a,b+db,true) for s in filter(!isnothing,seeds) for (a,b) in ((s.row[1],s.row[2]),)
        for db in (-15.,-10.,-5.,5.,10.,15.) if -1200<=b+db<=-400])
    all=vcat(coarse,scan_points(refined))
    open(joinpath(@__DIR__,"stationary.csv"),"w") do io
        println(io,join(LABELS,','))
        foreach(s->println(io,join((s.row[1:2]...,Int(s.row[3]),s.row[4],Int(s.row[5]),s.row[6:end]...),',')),all)
    end
    serialize(joinpath(@__DIR__,"stationary.jls"),all)
    write_mechanics(all)
    bands=(a->a==0.,a->0<a<=4.,a->4<a<=8.,a->8<a<=11.54,a->a>11.54)
    selected=NamedTuple[]
    for band in bands
        at=filter(d->band(d.row[1]) && viable(d),all)
        isempty(at) || push!(selected,argmax(score,at))
    end
    open(joinpath(@__DIR__,"selected.csv"),"w") do io
        println(io,"case,power_mW,bare_kHz,effective_kHz,min_stiffness_N_m,outer_joint")
        for (i,s) in enumerate(selected)
            println(io,join((i,s.row[1],s.row[2],s.row[4],s.row[7],s.row[13]),','))
        end
    end
    println("Selected ",[(s.row[1],s.row[2],s.row[4],s.row[13]) for s in selected]); flush(stdout)
end

if abspath(PROGRAM_FILE)==@__FILE__
    do_scan()
end
