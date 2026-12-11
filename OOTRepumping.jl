# Included inside OOT. Repumping uses a population jump model in the lab-z
# hyperfine basis. Outside the cooling cycle atoms drift under gravity.
const REPUMP_WAVELENGTH = 496.83e-9

"""LS-coupling (6s6d)³D₂ → ³P_J emission weights for J = 1, 2, including ω³, and their angular frequencies."""
function repump_ls_weights(atom=YB171)
    separation = only(l.freq for l in atom.lines if l.from_manifold==3 && l.to_manifold==7) -
                 only(l.freq for l in atom.lines if l.from_manifold==4 && l.to_manifold==7)
    centers = (2π*C0/REPUMP_WAVELENGTH + separation,2π*C0/REPUMP_WAVELENGTH)
    weights = ntuple(J->(2J+1)*abs2(Float64(
        PolarizabilityExplorer.wigner6j(1,J,1,2,2,1)))*centers[J]^3,2)
    return centers,weights
end

# Total (6s6d)³D₂ width. Start from the ³P₁ partial A recorded in Atom.jl
# (3.13e7 s⁻¹, Tang et al. CI+MBPT) and divide by the LS ³P₁ fraction (≈0.79).
# This gives ≈3.95e7 s⁻¹ (τ ≈ 25 ns), consistent with the reported
# stepwise-excitation lifetime τ(6s6d ³D₂) = 24.2(12) ns. Decays outside the
# ³P₁,₂ manifold (≈4 % by that lifetime) can be reserved with `other_branching`.
# This replaces an earlier hard-coded 8.47e7 s⁻¹ (τ = 11.8 ns), which disagreed
# with both Atom.jl and that measurement.
const REPUMP_LINEWIDTH = let (_,w) = repump_ls_weights()
    only(l.decay_rate for l in YB171.lines if l.from_manifold==3 && l.to_manifold==11)*sum(w)/w[1]
end
# Scale the measured 173Yb 6s6d ³D₂ A by the isotope ratio from ³P₁.
# Porsev et al., Tables 3–4, https://arxiv.org/abs/physics/9810011
const REPUMP_UPPER_HFS = -732.5e6 * (3957.833e6 / -1094.0e6)

repump_up(gravity::Tuple) = iszero(norm(gravity)) ? (1.,0.,0.) : gravity ./ -norm(gravity)
repump_up(gravity) = (gravity > 0 ? -1.0 : 1.0, 0.0, 0.0)

"""496.83 nm repumper. Power (W), 1/e² radius (m), and detuning (Hz)
from the F=5/2 → F′=5/2 component. A Cartesian complex polarization must
be transverse. `:linear`, `:sigma_plus`, and `:sigma_minus` are also accepted.
`linewidth` is total decay in s⁻¹. `other_branching` optionally reserves a
specified share for unmodeled permanent loss; the default uses only the
two modeled LS-allowed triplet branches.
"""
struct RepumpBeam
    power::Float64
    waist::Float64
    detuning::Float64
    direction::NTuple{3,Float64}
    polarization::NTuple{3,ComplexF64}
    linewidth::Float64
    upper_hfs::Float64
    other_branching::Float64

    function RepumpBeam(; power=1e-3, waist=1e-3, detuning=0.0,
                         direction=(1.,0.,0.), polarization=:linear,
                         linewidth=REPUMP_LINEWIDTH, upper_hfs=REPUMP_UPPER_HFS,
                         other_branching=0.0)
        all(isfinite,(power,waist,detuning,linewidth,upper_hfs,other_branching)) &&
            power>=0 && waist>0 && linewidth>0 && 0<=other_branching<1 ||
            throw(ArgumentError("invalid repumper parameters"))
        k = Tuple(Float64.(direction))
        length(k)==3 && all(isfinite,k) && norm(k)>0 ||
            throw(ArgumentError("repumper direction must be a finite nonzero 3-vector"))
        k = k ./ norm(k)
        e = if polarization isa Symbol
            ref = abs(k[3]) < 0.9 ? LAB_AXES[3] : LAB_AXES[2]
            u = ref .- dot(ref,k).*k
            u = u ./ norm(u)
            v = OOTPhysics.cross3(k,u)
            polarization === :linear ? complex.(u) :
            polarization === :sigma_plus ? (u .+ im.*v)./sqrt(2) :
            polarization === :sigma_minus ? (u .- im.*v)./sqrt(2) :
            throw(ArgumentError("unknown repumper polarization"))
        else
            Tuple(ComplexF64.(polarization))
        end
        length(e)==3 && all(isfinite,e) && norm(e)>0 && abs(dot(k,e)) <= 1e-12*norm(e) ||
            throw(ArgumentError("repumper polarization must be a nonzero transverse 3-vector"))
        new(power,waist,detuning,k,e./norm(e),linewidth,upper_hfs,other_branching)
    end
end

function default_repump_beam(gravity,transverse;kwargs...)
    if !transverse
        return RepumpBeam(;direction=repump_up(gravity),kwargs...)
    end
    reference_gravity = gravity isa Tuple ? OOTPhysics.to_grating_frame(gravity) : gravity
    beam = RepumpBeam(;direction=repump_up(reference_gravity),kwargs...)
    rotate = OOTPhysics.to_cooling_frame
    return RepumpBeam(;beam.power,beam.waist,beam.detuning,beam.linewidth,beam.upper_hfs,beam.other_branching,
                       direction=rotate(beam.direction),polarization=rotate(beam.polarization))
end

struct RepumpLevel
    manifold::Symbol
    two_f::Int
    two_m::Int
end
struct RepumpChannel
    destination::RepumpLevel
    rate::Float64
    omega::Float64
    kind::Symbol
end

struct RepumpModel
    beam::RepumpBeam
    omega::Float64
    partial_A::NTuple{2,Float64} # P₁, P₂
    channels::Dict{RepumpLevel,Vector{RepumpChannel}}
end

repump_levels(manifold,Fs) =
    [RepumpLevel(manifold,F,m) for F in Fs for m in -F:2:F]

function dipole_branch(Jl,Ju,l,u)
    abs(u.two_m-l.two_m) in (0,2) || return 0.
    fl,fu = l.two_f//2,u.two_f//2
    ml,mu = l.two_m//2,u.two_m//2
    abs(fl-fu)<=1 || return 0.
    q = mu-ml
    w = PolarizabilityExplorer.wigner6j(Jl,Ju,1,fu,fl,1//2)
    c = PolarizabilityExplorer.wigner3j(fu,1,fl,-mu,q,ml)
    return (2Ju+1)*(2fl+1)*(2fu+1)*abs2(Float64(w))*abs2(Float64(c))
end

function RepumpModel(beam::RepumpBeam;transverse=false)
    atom = YB171
    p1,p2 = (only(m for m in atom.manifolds if m.id==i) for i in (3,4))
    # Relative ³D₂→³P_J E1 strengths in LS coupling, with ω³ emission weights.
    centers,weights = repump_ls_weights(atom)
    partial = (beam.linewidth*(1-beam.other_branching)/sum(weights)) .* weights
    p1s,p2s,ds,gs = (repump_levels(:P1,(1,3)),repump_levels(:P2,(3,5)),
                     repump_levels(:D2,(3,5)),repump_levels(:ground,(1,)))
    hfs(A,two_j,state) = 2π * Atom.hyperfine_energy(A,0.,two_j,state.two_f,1)
    offsets(l,u,Ju,Au,lower) = hfs(Au,2Ju,u)-hfs(lower.A_hfs,lower.two_j,l)
    reference = RepumpLevel(:P2,5,5)
    omega = centers[2]+offsets(reference,RepumpLevel(:D2,5,5),2,beam.upper_hfs,p2)+2π*beam.detuning
    omega > 0 || throw(ArgumentError("repumper frequency must be positive"))
    channels = Dict(l=>RepumpChannel[] for l in vcat(p1s,p2s,ds))
    envelope = transverse ? OOTPhysics.to_grating_frame(beam.polarization) : beam.polarization
    polarization = map(u->abs2(dot(u,envelope)),LAB_SPHERICAL)
    for (J,lower,levels) in ((1,p1,p1s),(2,p2,p2s)), u in ds, l in levels
        strength = dipole_branch(J,2,l,u)
        iszero(strength) && continue
        frequency = centers[J]+offsets(l,u,2,beam.upper_hfs,lower)
        push!(channels[u],RepumpChannel(l,partial[J]*strength,frequency,:spontaneous))
        if J==2
            q = (u.two_m-l.two_m)÷2
            # Physical driven rate = W₀ times local intensity and detuning factors.
            d2 = 3π*OOTPhysics.EPS0*OOTPhysics.HBAR*C0^3*partial[J]*strength/centers[J]^3
            rate_per_intensity = 2d2*polarization[q+2]/(C0*OOTPhysics.EPS0*OOTPhysics.HBAR^2*beam.linewidth)
            push!(channels[l],RepumpChannel(u,rate_per_intensity,frequency,:absorption))
            push!(channels[u],RepumpChannel(l,rate_per_intensity,frequency,:stimulated))
        end
    end
    for u in ds
        beam.other_branching>0 && push!(channels[u],RepumpChannel(
            RepumpLevel(:lost,0,0),beam.linewidth*beam.other_branching,0.,:loss))
    end
    for u in p1s,l in gs
        strength = dipole_branch(0,1,l,u)
        iszero(strength) && continue
        frequency = cooling_line.freq+hfs(p1.A_hfs,p1.two_j,u)
        push!(channels[u],RepumpChannel(l,OpticalPumping.GAMMA*strength,frequency,:spontaneous))
    end
    return RepumpModel(beam,omega,partial,channels)
end

function repump_rate(channel,model,position,velocity,stimulated)
    channel.kind === :stimulated && !stimulated && return 0.
    channel.kind in (:spontaneous,:loss) && return channel.rate
    beam = model.beam
    axial = dot(position,beam.direction)
    radial = position .- axial.*beam.direction
    rayleigh = π*beam.waist^2/(2π*C0/model.omega)
    waist = beam.waist * hypot(1,axial/rayleigh)
    intensity = 2beam.power/(π*waist^2)*OOTPhysics.cooling_envelope(sum(abs2,radial),waist)
    delta = model.omega-channel.omega-model.omega/C0*dot(beam.direction,velocity)
    return channel.rate*intensity/(1+(2delta/beam.linewidth)^2)
end

# Absorption from the recorded lower 5d6s ³D₂ shelving route, followed by
# spontaneous emission to the sampled ³P₂ sublevel.
function shelved_level(config,position,density,rng)
    model = config.auxiliary_loss
    levels = repump_levels(:P2,(3,5))
    probabilities = zeros(length(levels))
    for pair in config.trap.pairs
        omega,polarization = auxiliary_light(pair,position)
        for band in model.bands
            amplitude = sum(p*D for (p,D) in zip(polarization,band.dipoles))
            excited = real.(diag(amplitude*density*amplitude'))
            two_f = size(amplitude,1)-1
            coefficient = inv(model.linewidth^2+4*(omega-band.omega)^2)
            for (i,l) in enumerate(levels), (k,population) in enumerate(excited)
                u = RepumpLevel(:D2,two_f,two_f-2(k-1))
                probabilities[i] += coefficient*max(0.,population)*dipole_branch(2,2,l,u)
            end
        end
    end
    return levels[weighted_event(probabilities,rng)]
end

function weighted_event(weights,rng)
    threshold = rand(rng)*sum(weights)
    for i in eachindex(weights)
        threshold -= weights[i]
        threshold < 0 && return i
    end
    return something(findlast(>(0),weights),firstindex(weights))
end

function auxiliary_drift(position,momentum,dt,config)
    gravity = gravity_vector(config)
    position = position .+ momentum .* (dt/config.mass) .+ (dt^2/2).*gravity
    momentum = momentum .+ (config.mass*dt).*gravity
    return position,momentum
end

function repump_recoil_direction(config,rng)
    direction = emission_direction(rng,2rand(rng)-1)
    return config.geometry===:transverse ? OOTPhysics.to_cooling_frame(direction) : direction
end

function auxiliary_dark_step(position,momentum,level,config,rng,stats;duration=config.time_step)
    dt = duration
    if level.manifold===:P2
        stats.p2_dwell += dt
        p,m = auxiliary_drift(position,momentum,dt,config)
        return p,m,level,0.
    end
    wait = randexp(rng)/OpticalPumping.GAMMA
    p,m = auxiliary_drift(position,momentum,min(wait,dt),config)
    wait>=dt && return p,m,level,0.
    ground = repump_levels(:ground,(1,))
    destination = ground[weighted_event([dipole_branch(0,1,l,level) for l in ground],rng)]
    p1 = only(m for m in YB171.manifolds if m.id==3)
    omega = cooling_line.freq+2π*Atom.hyperfine_energy(p1.A_hfs,0.,p1.two_j,level.two_f,1)
    recoil = OOTPhysics.HBAR*omega/C0
    stats.p1_decay_recoil_energy += recoil^2/(2config.mass)
    m = m .- recoil .* repump_recoil_direction(config,rng)
    return p,m,destination,dt-wait
end

function repump_step(position,momentum,level,config,rng;stats=nothing,duration=config.time_step)
    remaining = duration
    model = config.repumper
    while remaining > 0
        channels = model.channels[level]
        rates = map(c->repump_rate(c,model,position,momentum ./ config.mass,
                                  config.stimulated_emission),channels)
        total = sum(rates)
        wait = iszero(total) ? Inf : randexp(rng)/total
        dt = min(remaining,wait)
        position,momentum = auxiliary_drift(position,momentum,dt,config)
        if !isnothing(stats) && level.manifold===:P2
            stats.p2_dwell += dt
        end
        remaining -= dt
        wait > dt && break
        event = channels[weighted_event(rates,rng)]
        if event.kind === :spontaneous
            recoil = OOTPhysics.HBAR*event.omega/C0
            momentum = momentum .- recoil .* repump_recoil_direction(config,rng)
            if !isnothing(stats)
                if level.manifold===:D2
                    stats.repump_spontaneous += 1
                    stats.repump_recoil_energy += recoil^2/(2config.mass)
                else
                    stats.p1_decay_recoil_energy += recoil^2/(2config.mass)
                end
            end
        elseif event.kind !== :loss
            recoil = (event.kind === :absorption ? 1 : -1)*OOTPhysics.HBAR*model.omega/C0
            momentum = momentum .+ recoil .* model.beam.direction
            if !isnothing(stats)
                stats.repump_absorption += event.kind===:absorption
                stats.repump_stimulated += event.kind===:stimulated
                stats.repump_recoil_energy += recoil^2/(2config.mass)
            end
        end
        level = event.destination
        if level.manifold in (:ground,:lost) || (level.manifold === :P1 && level.two_f==3)
            break
        end
    end
    return position,momentum,level,remaining
end
