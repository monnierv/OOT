isdefined(@__MODULE__,:setup) || include("scan.jl")

function positions_for(test,n,seed)
    rng=Xoshiro(seed)
    lo,hi=test===:retention ? (0.,30e-6) : (250e-6,350e-6)
    [Tuple(normalize(randn(rng,3)).*cbrt(lo^3+rand(rng)*(hi^3-lo^3))) for _ in 1:n]
end

function cases()
    selection=readlines(joinpath(@__DIR__,"selected.csv"))[2:end]
    selected=map(selection) do line
        row=split(line,',')
        (;name="p"*row[1],a=parse(Float64,row[2]),b=parse(Float64,row[3]),d=206.,
          waist=120e-6,geometry=:combined)
    end
    controls=[
        (;name="transverse",a=51.5,b=-882.,d=0.,waist=200e-6,geometry=:transverse),
        (;name="displaced",a=0.,b=-400.,d=206.,waist=120e-6,geometry=:combined),
        (;name="previous_combined",a=38.625,b=-2368.3285016109,d=103.,waist=100e-6,geometry=:combined)
    ]
    return vcat(selected,controls)
end

function run_trajectory(setting,test;n=100,duration=.2,seed=19284,
                        outdir=@__DIR__,gravity=(0.,0.,-9.81),imbalance=0.)
    path=joinpath(outdir,"$(test)_$(setting.name)_$(n)_$(seed).jls")
    isfile(path) && return path
    c=setup(setting.a,setting.b;setting.d,setting.waist,setting.geometry,n,duration,gravity,imbalance)
    pos_seed=41072+seed-19284
    last_print=Ref(-2000)
    println("Running ",basename(path)); flush(stdout)
    r=OOT.simulate(c;initial_positions=positions_for(test,n,pos_seed),rng=Xoshiro(seed),
        parallel=true,yield_interval=100,progress=(done,total)->begin
            if done>=last_print[]+2000 || done==total
                println(basename(path)," ",done,"/",total)
                flush(stdout)
                last_print[]=done
            end
        end)
    metadata=(;setting,test,n,duration,seed,pos_seed,time_step=c.time_step,
        record_interval=c.record_interval,mass=c.mass,escaped_radius=c.escape_distance,
        gravity=c.gravity,imbalance,threads=Threads.nthreads(),center_effective_kHz=setting.b-scalar_shift_kHz(c))
    birth=test===:loading ? collect(range(0.,duration;length=n+1))[1:n] : zeros(n)
    tmp=path*".tmp"
    serialize(tmp,(;metadata,birth,times=r.times,positions=r.trajectories,momenta=r.momentum_history,
        states=r.state_history,escaped=r.escaped,lost=r.lost,loss_times=r.loss_times,
        first_cell_exit=r.first_site_exit,cell_half_width=OOT.well_half_width(c),
        excited_dwell=r.excited_dwell,absorption_counts=r.absorption_counts,emission_counts=r.emission_counts,
        auxiliary_photon_stats=r.auxiliary_photon_stats,shelving_times=r.shelving_times))
    mv(tmp,path;force=true)
    return path
end

if abspath(PROGRAM_FILE)==@__FILE__
    settings=cases()
    names=isempty(ARGS) ? getproperty.(settings,:name) : ARGS
    for name in names
        setting=only(filter(s->s.name==name,settings))
        for test in (:capture,:retention)
            run_trajectory(setting,test)
        end
    end
end
