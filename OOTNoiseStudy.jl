include("OOT.jl")
include("OOTTechnicalNoise.jl")
using .OOT, .OOTTechnicalNoise, Random, Statistics, LinearAlgebra, Serialization, Printf
const P = OOT.OOTPhysics
const C = OOT.C0
const HISTORICAL_BASE_LEVELS = (
    ideal=(path=0.,power=0.,point=0.,cool=0.,aux=0.,pol=0.,offset=0.,balance=0.,angle=0.,detune=0.,ext=Inf),
    low=(path=5.,power=.001,point=1.,cool=5e3,aux=10e3,pol=.05,offset=10.,balance=.01,angle=10.,detune=5e3,ext=35.),
    moderate=(path=25.,power=.005,point=10.,cool=20e3,aux=100e3,pol=.2,offset=50.,balance=.05,angle=100.,detune=25e3,ext=25.),
    high=(path=100.,power=.02,point=25.,cool=40e3,aux=1e6,pol=1.,offset=100.,balance=.15,angle=200.,detune=50e3,ext=20.))

# Extinction is a power ratio in dB; double the unwanted field amplitude.
const HISTORICAL_EXTREME = merge(map(x -> 2x, HISTORICAL_BASE_LEVELS.high),
    (ext=HISTORICAL_BASE_LEVELS.high.ext - 20log10(2),))
const HISTORICAL_LEVELS = merge(HISTORICAL_BASE_LEVELS, (high_reduced=merge(HISTORICAL_BASE_LEVELS.high,
    (cool=50e3, angle=250., point=25., detune=100e3)), extreme=HISTORICAL_EXTREME))
const PREVIOUS_HIGH = merge(HISTORICAL_LEVELS.high,(cool=100e3, angle=500., point=50., detune=100e3))

# Path in nm, pointing in µrad, dynamic polarization in degrees, field in gauss.
const LEVELS = (
    ideal=(path=0.,offset=0.,rf=0.,eom=0.,common=0.,differential=0.,balance=0.,point=0.,angle=0.,
           cool=0.,detune=0.,aux=0.,pol=0.,ext=Inf,field=0.),
    low=(path=5.,offset=10.,rf=0.,eom=34.9e-6,common=.001,differential=.0002,balance=.0012,point=1.,angle=20.,
         cool=1294.,detune=2000.,aux=20e3,pol=.01,ext=42.,field=0.),
    moderate=(path=25.,offset=50.,rf=0.,eom=34.9e-6,common=.005,differential=.001,balance=.0058,point=5.,angle=100.,
              cool=6470.,detune=10e3,aux=100e3,pol=.05,ext=35.,field=.25),
    high=(path=100.,offset=200.,rf=0.,eom=34.9e-6,common=.02,differential=.004,balance=.0232,point=20.,angle=400.,
          cool=25.88e3,detune=40e3,aux=400e3,pol=.2,ext=29.,field=.5),
    extreme=(path=200.,offset=400.,rf=0.,eom=34.9e-6,common=.04,differential=.008,balance=.0464,point=40.,angle=800.,
             cool=51.76e3,detune=80e3,aux=800e3,pol=.4,ext=26.,field=1.),
)

function checkpoint_settings(result)
    hasproperty(result,:noise_settings) && return result.noise_settings
    return result.level === :high ? PREVIOUS_HIGH : HISTORICAL_LEVELS[result.level]
end

function legacy_trace(t,n,band,seed; mechanical=false,mains=false,adverse=false,ρ=0.)
    fmin=min(4.,1/(length(t)*(t[2]-t[1])))
    weight(f) = (mechanical ? inv(1+(f/100)^2) : 1.) *
                (adverse && 800<=f<=1200 ? 100. : 1.)
    correlation = (1-ρ)*Matrix{Float64}(I,n,n) .+ ρ
    base = noise_trace(t;channels=n,rms=1., fmin,fmax=band,psd=weight,correlation,seed).ac
    if mains
        peaks = noise_trace(t;channels=n,rms=1.,fmin=0.,fmax=0.,
            lines=[(60.,1.),(120.,0.5),(180.,0.25)],correlation,seed=seed+1200).ac
        base = sqrt(.75).*base .+ sqrt(.20).*peaks
    end
    phases = 2π.*rand(Xoshiro(seed+1450),1,n)
    base .+= sqrt(.05).*sin.((2π * 0.7) .* t .+ phases)
    base .-= mean(base,dims=1)
    return base ./ sqrt.(mean(abs2,base;dims=1))
end

function perturbed_beam(k0,e0,angles,impurity,pivot_distance)
    k = collect(k0)
    u = normalize(collect(real.(e0)))
    v = cross(k,u)
    newk = normalize(k + angles[1]*u + angles[2]*v)
    # Minimal rotation from k to newk, followed by transverse Jones mixing.
    a = cross(k,newk)
    rotate(e) = e + cross(a,e) + cross(a,cross(a,e))/(1+dot(k,newk))
    rotated = rotate(collect(e0))
    rotated_u,rotated_v = rotate(u),rotate(v)
    other = norm(imag.(e0)) > 0.1 ?
        (rotated_u - im*sign(dot(imag.(e0),v))*rotated_v)/sqrt(2) : rotated_v
    return Tuple(newk),Tuple(normalize(rotated + impurity*other)),
           Tuple(pivot_distance*(newk-k))
end

function spectral_traces(t,seed,spectra;adverse=false,rf_rms=0.)
    sample_rate = 1/(t[2]-t[1])
    bank(n,offset,components;kwargs...) =
        OOTTechnicalNoise.spectral_bank(n,seed+offset,components;sample_rate,kwargs...)
    function mechanical(components)
        adverse || return components
        # Preserve the stress-test option by increasing weight in its original band.
        return map(components) do c
            merge(c,(psd=f->c.psd(f)*(800<=f<=1200 ? 100. : 1.),))
        end
    end
    elapsed = t .- first(t)
    sample(series) = [channel(x) for x in elapsed, channel in series]
    path = sample(bank(3,1,mechanical(spectra.path)))
    power_common = sample(bank(6,2,spectra.power_common;ρ=.6))
    power_differential = sample(bank(6,9,spectra.power_differential))
    point = sample(bank(24,3,mechanical(spectra.pointing);ρ=.15))
    freq = hcat(sample(bank(1,4,spectra.cooling_frequency)),sample(bank(1,6,spectra.auxiliary_frequency)))
    pol = sample(bank(12,5,spectra.polarization))
    eom = sample(bank(3,7,spectra.eom_phase))
    rf, rf_cycles = if iszero(rf_rms)
        zeros(length(t),3),zeros(length(t),3)
    else
        innovations = bank(3,10,spectra.rf_frequency)
        rf_rms .* sample(innovations),
            [rf_rms*noise_integral(channel,x) for x in elapsed, channel in innovations]
    end
    return (;path,power_common,power_differential,point,freq,pol,eom,rf,rf_cycles)
end

function build_schedule(c,t,level,seed; adverse=false,selected=:all,
                        spectral_model=:weighted, spectra=OOTTechnicalNoise.DEFAULT_SPECTRA, settings=LEVELS[level])
    excluded = startswith(string(selected),"without_") ? Symbol(chopprefix(string(selected),"without_")) : nothing
    active(kind) = selected===:all || selected===kind || (!isnothing(excluded) && excluded!==kind)
    s = settings
    if spectral_model === :weighted
        (;path,power_common,power_differential,point,freq,pol,eom,rf,rf_cycles) =
            spectral_traces(t,seed,spectra;adverse,rf_rms=s.rf)
    elseif spectral_model === :legacy
        path = legacy_trace(t,3,2000,seed+1;mechanical=true,mains=true,adverse)
        power_common = legacy_trace(t,6,5000,seed+2;ρ=.6)
        power_differential = legacy_trace(t,6,5000,seed+9)
        point = legacy_trace(t,24,2000,seed+3;mechanical=true,mains=true,ρ=.15)
        freq = legacy_trace(t,2,5000,seed+4)
        pol = legacy_trace(t,12,500,seed+5;mechanical=true)
        eom = noise_trace(t;channels=3,rms=1.,fmin=4.,fmax=2000.,seed=seed+7).ac
        rf = iszero(s.rf) ? zeros(length(t),3) : s.rf .* legacy_trace(t,3,2000,seed+10)
    else
        throw(ArgumentError("spectral_model must be :weighted or :legacy"))
    end
    rng = Xoshiro(seed+8)
    sign_path,sign_power,sign_freq = rand(rng,(-1.,1.),3),rand(rng,(-1.,1.),6),rand(rng,(-1.,1.))
    randn(rng,3)  # Keep the matched optical offsets from the original seeds.
    static_angle = rand(rng,(-1.,1.),24)
    impurity_phase = cis.(2π.*rand(rng,12))
    old = c.trap
    path_ac = 1e-9*(active(:phase) || selected===:phase_ac ? s.path : 0.) .* path
    path_static = 1e-9*(active(:phase) || selected===:phase_dc ? s.offset : 0.) .* sign_path
    path_m = path_ac .+ path_static'
    phase_enabled = active(:phase) || selected===:phase_ac
    phase = if spectral_model === :weighted
        wavelengths = [p.beam.wavelength for p in old.pairs]
        2π .* (path_m ./ wavelengths' .- (phase_enabled ? rf_cycles : zero(rf_cycles)))
    else
        hcat([relative_phase(t,path_m[:,j],phase_enabled ? rf[:,j] : zero(rf[:,j]),p.beam.wavelength)
              for (j,p) in enumerate(old.pairs)]...)
    end
    eom_phase = (phase_enabled ? s.eom : 0.) .* eom
    phase .+= eom_phase
    # 0.2 m differential delay converts shared master noise to differential phase.
    delay_phase = (active(:frequency) ? 2π*.2/C*s.aux : 0.) .* freq[:,2]
    phase .+= delay_phase
    pair_geometry = map(P.beam_geometry,old.pairs)
    carrier = map(p->C/p.beam.wavelength,old.pairs)
    models = (OOT.GROUND_POLARIZABILITY_MODEL,OOT.COOLING_VECTOR_TENSOR_MODEL)
    response(ν) = map(m->OOT.PolarizabilityExplorer.polarizabilities(m,C/ν*1e9),models)
    # Linearize around each carrier over excursions much smaller than its optical detuning.
    slopes = map(carrier) do ν
        a,b = response(ν+1e6),response(ν-1e6)
        map((x,y)->map((xx,yy)->(xx-yy)/2e6,x,y),a,b)
    end
    # The budget gives a magnitude only. Use a fixed Cartesian +z field.
    B = (0.,0.,active(:magnetic) ? s.field*1e-4 : 0.)
    grid = map(eachindex(t)) do i
        angles(j) = active(:pointing) ?
            ((s.point*point[i,2j-1]+s.angle*static_angle[2j-1])*1e-6,
             (s.point*point[i,2j]+s.angle*static_angle[2j])*1e-6) : (0.,0.)
        impurity(j) = active(:polarization) ?
            10.0^(-s.ext/20)*impurity_phase[j] + deg2rad(s.pol)*pol[i,j] : 0im
        function scale(j)
            active(:intensity) || return 1.
            pair = (j+1)÷2
            common = 1+s.common*power_common[i,pair]
            contrast = s.balance*sign_power[pair]+s.differential*power_differential[i,pair]
            return common*(1+(isodd(j) ? contrast : -contrast))
        end
        δν = active(:frequency) ? s.aux*freq[i,2] : 0.
        pairs = ntuple(3) do j
            p = old.pairs[j]
            b = p.beam
            g = pair_geometry[j]
            beams = ntuple(2) do k
                m = 2j-2+k
                perturbed_beam(g.directions[k],g.polarizations[k],angles(m),impurity(m),.2)
            end
            geometry = P.PairPerturbation(ntuple(k->beams[k][1],2),
                ntuple(k->beams[k][2],2),ntuple(k->p.center .+ beams[k][3],2))
            pivot_phase = (2π*(carrier[j]+δν)/C)*.2*
                (dot(beams[1][1],g.directions[1])-dot(beams[2][1],g.directions[2]))
            beam = P.BeamPair(;wavelength=C/(carrier[j]+δν),
                powers=ntuple(k->b.powers[k]*scale(2j-2+k),2),b.waists,b.half_angle,
                phase=b.phase+phase[i,j]+pivot_phase,b.center,b.orientation,b.p_forward,b.matched)
            P.MirroredBeamPair(beam,p.grating,p.propagation,p.center,geometry)
        end
        responses = map(old.pair_responses,slopes) do pair,slope
            map((a,d)->map((x,y)->x+δν*y,a,d),pair,slope)
        end
        trap = OOT.OpticalTrap(pairs,old.excited,old.conservative_manifold,old.tensor_polarizability,
            old.available_tensor_polarizability,old.ground_scalar,old.excited_scalar,responses,B)
        lasers = ntuple(6) do j
            l = c.molasses_lasers[j]
            k,e,r = perturbed_beam(l.propagation_axis,OOT.cooling_jones(l),angles(6+j),impurity(6+j),.2*l.direction)
            ν = l.frequency + (active(:frequency) ? s.cool*freq[i,1]+s.detune*sign_freq : 0.)
            OOT.LaserParams(ν,l.intensity*scale(6+j),l.direction,l.polarization;
                           l.axis,l.waist,propagation_axis=k,center=r,jones=e)
        end
        # Solve the three shifted fringe phase equations. Mechanical equilibrium
        # can differ in the presence of magnetic fields or imbalanced cooling.
        G = reduce(vcat,map(p->begin
            k = P.beam_geometry(p).directions
            collect((2π/p.beam.wavelength).*(k[1].-k[2]))'
        end,pairs))
        center = Tuple(-(G\[pairs[j].beam.phase-old.pairs[j].beam.phase for j in 1:3]))
        (;trap,center,lasers)
    end
    static = (;path_m=path_static, power_contrast=(active(:intensity) ? s.balance : 0.).*sign_power,
        pointing_rad=1e-6*(active(:pointing) ? s.angle : 0.).*static_angle,
        detuning_hz=active(:frequency) ? s.detune*sign_freq : 0.,
        polarization_jones=(active(:polarization) ? 10.0^(-s.ext/20) : 0.).*impurity_phase)
    diagnostics = (;path=path_m,path_ac,power_common=s.common.*power_common,
        power_differential=s.differential.*power_differential,point,freq,phase,pol,rf,eom_phase,delay_phase,
        t,spectral_model,background_field=B,static)
    return grid,diagnostics
end

function characterize(c,schedule,centers; stride=250)
    frames = unique([collect(1:stride:length(centers));length(centers)])
    records = map(frames) do i
        local_config = isnothing(schedule) ? c : OOT.with_lasers(
            OOT.with_trap(c,schedule[i].trap),schedule[i].lasers)
        center = centers[i]
        position = center
        force = OOT.local_force_coefficients(local_config;position)
        for _ in 1:8
            norm(force.force) < 1e-24 && break
            isfinite(cond(force.position_jacobian)) || break
            shift = force.position_jacobian \ collect(force.force)
            norm(shift) < 1e-10 && break
            norm(shift) > 5e-6 && (shift .*= 5e-6/norm(shift))
            position = position .- Tuple(shift)
            maximum(abs,OOT.cell_coordinates(position.-center,c)) < OOT.well_half_width(c) || break
            force = OOT.local_force_coefficients(local_config;position)
        end
        inside = maximum(abs,OOT.cell_coordinates(position.-center,c)) < OOT.well_half_width(c)
        stable = inside && norm(force.force) < 1e-24 && maximum(real,force.eigenvalues)<0
        K = -(force.position_jacobian + force.position_jacobian')/2
        (; time=(i-1)*c.time_step,fringe=center,equilibrium=position,stable,
           stiffness=eigvals(Symmetric(K)),force_residual=norm(force.force))
    end
    return records
end

function summarize(r,centers,axes)
    n = r.config.atom_count
    ids = findall(r.endpoint_containment)
    mass = r.config.mass
    widths = isempty(ids) ? fill(NaN,3) :
        1e6.*sqrt.(mean(abs2,reduce(hcat,[axes' * collect(r.positions[i].-last(centers)) for i in ids]);dims=2))[:]
    lab = isempty(ids) ? NaN : 1e6sqrt(mean(i->sum(abs2,r.positions[i]),ids))
    T = length(ids)<2 ? fill(NaN,3) :
        1e6.*vec(var(axes' * reduce(hcat,collect.(r.momenta[ids]));dims=2,corrected=false))./(mass*OOT.k_B)
    exposure = sum(r.active_steps)*r.config.time_step
    (;n,first_exits=count(isfinite,r.first_site_exit),sustained=count(r.sustained_containment),endpoint=length(ids),escape=count(r.escaped),
      loss=count(r.lost), T_uK=T,relative_width_um=widths,lab_rms_um=lab,
      center_rms_um=1e6sqrt(mean(x->sum(abs2,x),centers)),
      spontaneous_rate=sum(r.emission_counts[1,:])/exposure)
end

function main(args=ARGS)
    level = Symbol(get(args,1,"moderate"))
    seed = parse(Int,get(args,2,"701"))
    steps = parse(Int,get(args,3,"25000"))
    count = parse(Int,get(args,4,"100"))
    tag = get(args,5,"all")
    spectral_model = Symbol(get(ENV,"OOT_NOISE_SPECTRAL_MODEL","weighted"))
    wavelength_nm = length(args)>=6 ? parse(Float64,args[6]) : nothing
    auxiliary_wavelength = isnothing(wavelength_nm) ? nothing : wavelength_nm*1e-9
    sources = ("phase","intensity","frequency","pointing","polarization","magnetic")
    tag in ("all","adverse","phase_ac","phase_dc",sources...,("without_" .* sources)...) ||
        throw(ArgumentError("unknown optical noise selector: $tag"))
    output = get(ENV,"OOT_NOISE_OUTPUT",joinpath(@__DIR__,"noise_results_updated_budget"))
    mkpath(output)
    c = initialize_oot(;geometry=:transverse,atom_count=count,total_steps=steps,record_interval=25,auxiliary_wavelength)
    t = range(0.,step=c.time_step,length=steps+1)
    starts = P.to_cooling_frame.(OOT.central_load_positions(Xoshiro(14787),count,0.7*OOT.well_half_width(c)))
    schedule,diagnostics = level===:ideal ? (nothing,nothing) :
        build_schedule(c,t,level,seed;spectral_model,adverse=tag=="adverse",selected=tag=="adverse" ? :all : Symbol(tag))
    centers = isnothing(schedule) ? fill((0.,0.,0.),length(t)) : getproperty.(schedule,:center)
    last_reported = Ref(-1)
    function progress(done,total)
        if done != last_reported[] && (done==total || done÷2500>last_reported[]÷2500 || last_reported[]<0)
            println(level," ",done,"/",total)
            flush(stdout)
            last_reported[] = done
        end
    end
    r = simulate(c;rng=Xoshiro(2401),initial_positions=starts,parallel=true,trap_schedule=schedule,progress)
    K = OOT.local_force_coefficients(c).position_jacobian
    axes = eigen(Symmetric(-(K+K')/2)).vectors
    stats = summarize(r,centers,axes)
    suffix = isnothing(wavelength_nm) ? "" : "_$(wavelength_nm)nm"
    model_suffix = spectral_model === :weighted ? "_weighted" : ""
    file = joinpath(output,"$(level)_$(seed)_$(tag)_$(steps)_$(count)$(suffix)$(model_suffix).jls")
    noise_settings = LEVELS[level]
    serialize(file*".tmp",(;stats,r,centers,axes,diagnostics,level,seed,tag,noise_settings,wavelength_nm))
    mv(file*".tmp",file;force=true)
    equilibria = characterize(c,schedule,centers)
    serialize(file*".tmp",(;stats,r,centers,axes,diagnostics,level,seed,tag,equilibria,noise_settings,wavelength_nm))
    mv(file*".tmp",file;force=true)
    println(stats)
end

abspath(PROGRAM_FILE) == (@__FILE__) && main()
