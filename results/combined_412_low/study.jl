include("../../OOTNoiseStudy.jl")

const N=20
const STEPS=2500
const DT=1e-5
const NOISE_SEED=701
const LOAD_SEED=41072
const EVENT_SEED=19284
BLAS.set_num_threads(1)

function with_responses(trap,pairs,responses)
    OOT.OpticalTrap(pairs,trap.excited,trap.conservative_manifold,trap.tensor_polarizability,
        trap.available_tensor_polarizability,trap.ground_scalar,trap.excited_scalar,responses,trap.background_field)
end

function angled_schedule(config)
    trap=config.trap
    responses=trap.pair_responses
    angled=with_responses(trap,trap.pairs,OOT.angled_responses(responses))
    clock=range(0.;step=DT,length=STEPS+1)
    noisy,diagnostics=build_schedule(OOT.with_trap(config,angled),clock,:low,NOISE_SEED)
    # Reattach the exact displaced operators. Do not use the perturbed cooling lasers.
    schedule=map(noisy) do frame
        response=OOT.CombinedResponses(frame.trap.pair_responses,responses.displaced)
        updated=with_responses(trap,frame.trap.pairs,response)
        (;trap=updated,center=(0.,0.,0.))
    end
    return schedule,diagnostics,getproperty.(noisy,:center)
end

function main_study()
    config=OOT.initialize_oot(;geometry=:combined,atom_count=N,total_steps=STEPS,time_step=DT,
        record_interval=10,initial_temperature=10e-6,auxiliary_power=2e-3,auxiliary_waist=120e-6,
        detuning=-930e3,vertical_cooling_imbalance=.02,gravity=(0.,0.,-9.81),
        escape_distance=1e-3,auxiliary_photon_scattering=true)
    trap=config.trap
    displaced=OOT.displaced_responses(trap.pair_responses)
    @assert isapprox(3π*(500e-6)^2*first(displaced).peak,.412;rtol=1e-12)
    schedule,noise,fringe_centers=angled_schedule(config)
    @assert all(f->OOT.displaced_responses(f.trap.pair_responses)===displaced,schedule)
    @assert all(f->!hasproperty(f,:lasers),schedule)
    serialize(joinpath(@__DIR__,"noise.jls"),(;noise,fringe_centers,settings=LEVELS.low,seed=NOISE_SEED))
    for test in (:capture,:retention)
        rng=Xoshiro(LOAD_SEED)
        lo,hi=test===:capture ? (250e-6,350e-6) : (0.,30e-6)
        positions=[Tuple(normalize(randn(rng,3)).*cbrt(lo^3+rand(rng)*(hi^3-lo^3))) for _ in 1:N]
        path=joinpath(@__DIR__,"$(test)_d412_20_19284.jls")
        isfile(path) && continue
        println("Running ",test);flush(stdout)
        r=OOT.simulate(config;initial_positions=positions,rng=Xoshiro(EVENT_SEED),
            parallel=true,trap_schedule=schedule,yield_interval=100,progress=(n,total)->begin
                if n%500==0
                    println(test," ",n,"/",total);flush(stdout)
                end
            end)
        setting=(;name="d412",a=2.,b=-930.,d=412.,waist=120e-6,geometry=:combined)
        H=OOT.local_stark_hamiltonians((0.,0.,0.),trap)
        effective=setting.b-real(tr(H[2])/4-tr(H[1])/2)/(2π*1000)
        metadata=(;setting,test,n=N,duration=STEPS*DT,seed=EVENT_SEED,pos_seed=LOAD_SEED,
            time_step=DT,record_interval=config.record_interval,mass=config.mass,
            escaped_radius=config.escape_distance,gravity=config.gravity,imbalance=.02,
            threads=Threads.nthreads(),center_effective_kHz=effective)
        data=(;metadata,birth=zeros(N),times=r.times,positions=r.trajectories,momenta=r.momentum_history,
            states=r.state_history,escaped=r.escaped,lost=r.lost,loss_times=r.loss_times,
            first_cell_exit=r.first_site_exit,cell_half_width=OOT.well_half_width(config),
            excited_dwell=r.excited_dwell,absorption_counts=r.absorption_counts,emission_counts=r.emission_counts,
            auxiliary_photon_stats=r.auxiliary_photon_stats,shelving_times=r.shelving_times)
        serialize(path*".tmp",data)
        mv(path*".tmp",path;force=true)
    end
end

main_study()
