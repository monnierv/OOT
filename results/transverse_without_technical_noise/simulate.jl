include(joinpath(@__DIR__, "..", "..", "OOT.jl"))
using Random, LinearAlgebra, Printf, TOML
const OUT = get(ENV, "OOT_SLIDE_OUTPUT", @__DIR__)
const STEPS = parse(Int, get(ENV, "OOT_SLIDE_STEPS", "25000"))
const RECORD_INTERVAL = parse(Int, get(ENV, "OOT_SLIDE_RECORD_INTERVAL", "10"))
const P = OOT.OOTPhysics
const LOAD_SEED = 30210
const DYNAMICS_SEED = 40300
const RADIUS = 30e-6
const N = 100
BLAS.set_num_threads(1)

configuration(n) = OOT.initialize_oot(;geometry=:transverse,atom_count=n,
    initial_temperature=10e-6,total_steps=STEPS,record_interval=RECORD_INTERVAL,
    auxiliary_photon_scattering=true,metastable_repumping=true)

function write_configuration(c)
    d = OOT.initialize_oot(;geometry=:transverse)
    for key in (:molasses_lasers,:geometry,:mass,:initial_temperature,:time_step,
                :gravity,:occupied_force,:stimulated_emission)
        @assert getproperty(c,key)==getproperty(d,key)
    end
    @assert c.trap.pairs==d.trap.pairs && all(iszero,c.trap.background_field)
    @assert c.auxiliary_photon_scattering && !isnothing(c.repumper)
    pairs = [Dict("wavelength_m"=>p.beam.wavelength,"powers_W"=>collect(p.beam.powers),
        "waists_m"=>collect(p.beam.waists),"half_angle_rad"=>p.beam.half_angle,"phase_rad"=>p.beam.phase,
        "center_m"=>collect(p.center),"grating"=>collect(p.grating),"bisector"=>collect(p.propagation),
        "directions"=>map(collect,collect(P.beam_geometry(p).directions)),
        "polarizations"=>map(collect,collect(P.beam_geometry(p).polarizations))) for p in c.trap.pairs]
    beams = [Dict("frequency_Hz"=>b.frequency,"peak_W_m2"=>b.intensity,"waist_m"=>b.waist,
        "power_W"=>b.intensity*π*b.waist^2/2,"direction"=>collect(OOT.laser_direction(b)),
        "center_m"=>collect(b.center),"helicity"=>string(b.polarization)) for b in c.molasses_lasers]
    params=Dict("geometry"=>"transverse","atom_count"=>N,"mass_kg"=>c.mass,"load_seed"=>LOAD_SEED,
        "dynamics_seed_base"=>DYNAMICS_SEED,"dynamics_parallel_streams_per_batch"=>10,"time_step_s"=>c.time_step,
        "steps"=>c.total_steps,"record_every_steps"=>c.record_interval,"initial_temperature_K"=>c.initial_temperature,
        "initial_radius_m"=>RADIUS,"initial_positions"=>"uniform sphere by volume",
        "initial_velocities"=>"independent mean-zero Maxwell–Boltzmann Cartesian components",
        "molasses_preparation"=>"represented by initial distribution; no separate molasses run",
        "technical_noise"=>false,"static_imperfections"=>false,
        "nominal_auxiliary_wavelength_m"=>OOT.TRANSVERSE_WAVELENGTH,"background_field_T"=>collect(c.trap.background_field),
        "gravity_m_s2"=>collect(OOT.gravity_vector(c)),"occupied_state_force"=>c.occupied_force,
        "stimulated_emission"=>c.stimulated_emission,"optical_pumping"=>true,"tensor"=>true,
        "auxiliary_scattering"=>true,"repumping"=>true,"cooling_saturation_per_beam"=>first(c.molasses_lasers).intensity/OOT.cooling_saturation_intensity,
        "bare_cooling_detuning_Hz"=>first(c.molasses_lasers).frequency-OOT.resonance,
        "central_cell_half_width_m"=>OOT.well_half_width(c),"mechanical_cutoff_grating_m"=>c.escape_half_width,
        "mechanical_cutoff_radial_m"=>c.escape_distance,"auxiliary_pairs"=>pairs,"cooling_beams"=>beams,
        "repumper"=>Dict("power_W"=>c.repumper.beam.power,"waist_m"=>c.repumper.beam.waist,
            "detuning_Hz"=>c.repumper.beam.detuning,"wavelength_m"=>OOT.REPUMP_WAVELENGTH,
            "direction"=>collect(c.repumper.beam.direction),
            "other_branching"=>c.repumper.beam.other_branching,
            "polarization_real"=>real.(collect(c.repumper.beam.polarization)),
            "polarization_imag"=>imag.(collect(c.repumper.beam.polarization))))
    open(io->TOML.print(io,params;sorted=true),joinpath(OUT,"configuration.toml"),"w")
end

function diagnostics(c)
    r=(0.,0.,0.)
    f=OOT.trap_observables(r,c.trap).excited
    G=hcat(collect(f.field_gradx),collect(f.field_grady),collect(f.field_gradz))
    # Shared dressed stationary force includes cooling and occupied-state Stark
    # forces; metastable population and auxiliary recoil are trajectory processes.
    force=OOT.local_force_coefficients(c)
    K=-force.position_jacobian
    eig=eigen(Symmetric((K+K')/2))
    H=OOT.local_stark_hamiltonians(r,c.trap)
    energies=map(h->eigvals(Hermitian(h))./(2π),H)
    A=OOT.local_optical_operators(c,map(h->eigen(Hermitian(h)),H),r,r)
    dressed=map(h->eigen(Hermitian(h)),H)
    _,ρe=OOT.dressed_stationary(c,r,r).densities
    ρg=OOT.dressed_stationary(c,r,r).densities[1]
    Gpop=real.(diag(dressed[1].vectors'*ρg*dressed[1].vectors))
    detunings=[first(c.molasses_lasers).frequency-OOT.resonance-e+g for e in energies[2],g in energies[1]]
    weights=sum(abs2.(dressed[2].vectors'*a*dressed[1].vectors) for a in A).*reshape(Gpop,1,:)
    info=Dict("gradient_T_per_m_rows"=>map(collect,eachrow(G)),
      "gradient_eigenvalues_T_per_m"=>real.(eigvals(G)),
      "gradient_eigenvalues_imag_T_per_m"=>imag.(eigvals(G)),
      "stiffness_N_per_m_rows"=>map(collect,eachrow(K)),
      "damping_kg_per_s_rows"=>map(collect,eachrow(force.damping)),
      "principal_axis_vectors_rows"=>map(collect,eachrow(eig.vectors)),
      "principal_stiffness_N_per_m"=>eig.values,
      "principal_axis_damping_kg_per_s"=>diag(eig.vectors'*force.damping*eig.vectors),
      "mechanical_eigenvalue_real_per_s"=>real.(force.eigenvalues),
      "force_at_origin_N"=>collect(force.force),
      "center_detuning_Hz"=>sum(weights.*detunings)/sum(weights),
      "center_detuning_min_Hz"=>minimum(detunings),"center_detuning_max_Hz"=>maximum(detunings))
    open(io->TOML.print(io,info;sorted=true),joinpath(OUT,"center.toml"),"w")
end

function save_batch(index,c,starts)
    inds=((index-1)*10+1):(index*10)
    println("Starting batch ",index); flush(stdout)
    r=OOT.simulate(c;initial_positions=starts[inds],rng=Xoshiro(DYNAMICS_SEED+index),parallel=true)
    tag=joinpath(OUT,"batch_$(index)")
    open(tag*"_trajectory.csv","w") do io
        println(io,"atom,t_s,x_m,y_m,z_m,vx_m_s,vy_m_s,vz_m_s,state")
        for (i,j) in enumerate(inds), k in eachindex(r.times[i])
            println(io,join((j,r.times[i][k],r.trajectories[i][k]...,
                (r.momentum_history[i][k]./c.mass)...,r.state_history[i][k]),','))
        end
    end
    open(tag*"_events.csv","w") do io
        println(io,"atom,first_exit_s,escaped,lost,loss_time_s,active_steps,spontaneous,stimulated,absorption,auxiliary,shelved,repumped,p2_dwell_s")
        for (i,j) in enumerate(inds)
            a=r.auxiliary_photon_stats[i]
            println(io,join((j,r.first_site_exit[i],Int(r.escaped[i]),Int(r.lost[i]),r.loss_times[i],
                r.active_steps[i],r.emission_counts[1,i],r.emission_counts[2,i],r.absorption_counts[i],
                a.events,a.shelved,length(r.repumping_times[i]),a.p2_dwell),','))
        end
    end
    println("Finished batch ",index); flush(stdout)
end

function main()
    mkpath(OUT)
    c=configuration(10)
    archived_config = joinpath(OUT, "configuration.toml")
    if isfile(archived_config)
        archived_detuning = TOML.parsefile(archived_config)["bare_cooling_detuning_Hz"]
        current_detuning = first(c.molasses_lasers).frequency - OOT.resonance
        archived_detuning == current_detuning ||
            error("Archived detuning differs from the current default. Set OOT_SLIDE_OUTPUT to a fresh directory.")
    end
    starts=P.to_cooling_frame.(OOT.central_load_positions(Xoshiro(LOAD_SEED),N,RADIUS))
    @assert maximum(p->norm(p),starts)<=RADIUS
    if isempty(ARGS) || ARGS==["diagnostics"]
        write_configuration(c)
        diagnostics(c)
    end
    ARGS==["diagnostics"] && return
    @assert Threads.nthreads() >= 10 "Use at least 10 Julia threads for the matched batch RNG streams"
    indices=isempty(ARGS) ? (1:10) : parse.(Int,ARGS)
    for i in indices
        isfile(joinpath(OUT,"batch_$(i)_events.csv")) && continue
        save_batch(i,c,starts)
    end
end
main()
