# Included inside OOT. The same weak-excitation rate operator feeds the
# legacy shelving hazard and the resolved auxiliary photon-jump mode.
# Auxiliary light excites ³P₁(F=3/2) off-resonantly to the (6s5d)³D₁ and ³D₂
# levels. Each intermediate decays to ³P₀, ³P₁ or ³P₂ by its recorded partial
# Einstein A coefficients; ³P₀ and ³P₂ are dark to the cooling light.
const AUXILIARY_INTERMEDIATES = (6,7)   # Atom.jl ids of (6s5d)³D₁, (6s5d)³D₂
const TRIPLET_P = ((2,:P0,(1,)),(3,:P1,(1,3)),(4,:P2,(3,5)))   # (id, label, 2F values)
const DARK_MANIFOLDS = (:P0,:P2)

struct AuxiliaryLossBand
    omega::Float64
    dipoles::NTuple{3,Matrix{Float64}}
    manifold::Int32                 # intermediate manifold id
    two_j::Int                      # 2J of the intermediate level
    linewidth::Float64              # total intermediate decay rate (s⁻¹)
    branches::NTuple{3,Float64}     # decay fractions to ³P₀, ³P₁, ³P₂
end

struct AuxiliaryLossModel
    bands::Vector{AuxiliaryLossBand}
end

dark_branching(band::AuxiliaryLossBand) = band.branches[1]+band.branches[3]

function auxiliary_loss_model(atom=YB171; intermediates=AUXILIARY_INTERMEDIATES)
    bands = Dict{Tuple{Int32,Float64},AuxiliaryLossBand}()
    for id in intermediates
        line = only(l for l in atom.lines if l.from_manifold==3 && l.to_manifold==id)
        decay = filter(l -> l.to_manifold==id,atom.lines)
        linewidth = sum(l->l.decay_rate,decay)
        branches = ntuple(k->sum((l.decay_rate for l in decay if l.from_manifold==TRIPLET_P[k][1]);init=0.)/linewidth,3)
        isapprox(sum(branches),1;atol=1e-12) ||
            throw(ArgumentError("intermediate $id decays outside ³P₀,₁,₂"))
        two_j = only(m.two_j for m in atom.manifolds if m.id==id)
        for edge in atom.transitions
            edge.line_id == line.id || continue
            lower,upper = atom.states[edge.from_id],atom.states[edge.to_id]
            lower.two_f == 3 || continue
            F,Fp = lower.two_f//2,upper.two_f//2
            m,mp = lower.two_mf//2,upper.two_mf//2
            omega = line.freq+2π*(upper.energy-lower.energy)
            band = get!(bands,(Int32(id),omega)) do
                AuxiliaryLossBand(omega,ntuple(_->zeros(Int(2Fp+1),4),3),id,two_j,linewidth,branches)
            end
            reduced = sqrt(PolarizabilityExplorer.hyperfine_dipole2(line,lower,upper,atom.two_i//2))
            threej = Float64(PolarizabilityExplorer.wigner3j(Fp,1,F,-mp,edge.q,m))
            band.dipoles[edge.q+2][Int(Fp-mp+1),Int(F-m+1)] =
                (-1)^Int(Fp-mp)*reduced*threej
        end
    end
    return AuxiliaryLossModel(sort!(collect(values(bands));by=b->b.omega))
end

function auxiliary_light(pair,position)
    beam = auxiliary_beam(pair)
    center = pair isa OOTPhysics.MirroredBeamPair ? pair.center : (beam.center[1],0.0,beam.center[2])
    offset = position .- center
    (k1,k2),(e1,e2) = OOTPhysics.beam_geometry(pair)
    i1 = first(OOTPhysics.gaussian_at(beam,1,k1,offset))
    i2 = first(OOTPhysics.gaussian_at(beam,2,k2,offset))
    omega = 2π*C0/beam.wavelength
    phase = (omega/C0)*dot(k1 .- k2,offset)+beam.phase
    field = collect(sqrt(i1).*e1 .+ (sqrt(i2)*cis(-phase)).*e2)
    OOTPhysics.rotated_grating(pair) && (field = collect(OOTPhysics.to_grating_frame(field)))
    polarization = map(u->dot(u,field),LAB_SPHERICAL)
    return omega,polarization
end

# Displaced carriers are incoherent even within each counter-helicity pair.
function auxiliary_light(beam::NamedTuple,position)
    x=dot(beam.u,position)-beam.offset
    y=dot(beam.v,position)
    amplitude=sqrt(beam.peak)*exp(-beam.falloff*(x*x+y*y)/2)
    return beam.omega,amplitude.*beam.polarization
end

auxiliary_sources(trap)=trap.pair_responses isa CombinedResponses ?
    (filter(p->any(>(0),p.beam.powers),trap.pairs)...,
     displaced_responses(trap.pair_responses)...) : trap.pairs

function auxiliary_recoil_axis(pair)
    directions=OOTPhysics.beam_geometry(pair).directions
    return (directions[1].+directions[2])./2,OOTPhysics.rotated_grating(pair)
end
auxiliary_recoil_axis(beam::NamedTuple) = beam.k,true

"""Positive scattering-rate operator on ³P₁ F=3/2 (s⁻¹).

Use the bare hyperfine detunings and the total width of each (6s5d)³D_J
intermediate. Pair fields interfere coherently, while rates add across
mutually incoherent pairs. The weak-excitation rate expression uses bare
auxiliary transition frequencies and sums the resolved intermediate
hyperfine contributions incoherently. Pass `weight=dark_branching` for the
rate into the dark ³P₀ and ³P₂ manifolds. Recoil and the decay destination
are sampled at the jump.
"""
function auxiliary_scattering_operator(model, pairs, position; weight=band->1.0)
    result = zeros(ComplexF64,4,4)
    for pair in pairs
        omega,polarization = auxiliary_light(pair,position)
        for band in model.bands
            w = weight(band)
            iszero(w) && continue
            dipole = sum(p*D for (p,D) in zip(polarization,band.dipoles))
            omega_rabi_squared = 2/(C0*OOTPhysics.EPS0*OOTPhysics.HBAR^2)
            coefficient = w*omega_rabi_squared*band.linewidth /
                          (band.linewidth^2+4*(omega-band.omega)^2)
            result .+= coefficient .* (dipole'*dipole)
        end
    end
    return Hermitian(result)
end

auxiliary_loss_probability(hazard) = -expm1(-hazard)

# Per-trajectory counters for the resolved weak-excitation scattering model.
Base.@kwdef mutable struct AuxiliaryPhotonStats
    events::Int = 0
    returned::Int = 0
    shelved::Int = 0          # entries into ³P₀ or ³P₂
    shelved_p0::Int = 0
    shelved_p2::Int = 0
    expected::Float64 = 0.
    p0_dwell::Float64 = 0.
    p2_dwell::Float64 = 0.
    aux_recoil_energy::Float64 = 0.
    repump_recoil_energy::Float64 = 0.
    p1_decay_recoil_energy::Float64 = 0.
    repump_absorption::Int = 0
    repump_stimulated::Int = 0
    repump_spontaneous::Int = 0
end

# Sample which internally coherent pair and resolved upper hyperfine level
# scattered. Distinct optical pair frequencies are mutually incoherent.
function auxiliary_decay_event(rng,model,pairs,position,psi)
    candidates = [(pair,band,omega,amplitude,
                   band.linewidth*sum(abs2,amplitude)/(band.linewidth^2+4*(omega-band.omega)^2))
        for pair in pairs for (omega,polarization) in (auxiliary_light(pair,position),)
        for band in model.bands
        for amplitude in (sum(p*D for (p,D) in zip(polarization,band.dipoles))*psi,)]
    pair,band,omega,amplitude,_ = candidates[weighted_event(map(last,candidates),rng)]
    # Resolve the lab hyperfine decay channels by their line strengths. The
    # emitted polarization and photon direction are not observed here.
    two_f = length(amplitude)-1
    upper = RepumpLevel(:D,two_f,two_f-2*(weighted_event(abs2.(amplitude),rng)-1))
    id,manifold,Fs = TRIPLET_P[weighted_event(collect(band.branches),rng)]
    J = only(m.two_j for m in YB171.manifolds if m.id==id)÷2
    levels = repump_levels(manifold,Fs)
    level = levels[weighted_event([dipole_branch(J,band.two_j÷2,l,upper) for l in levels],rng)]
    line = only(l for l in YB171.lines if l.from_manifold==id && l.to_manifold==band.manifold)
    lower = only(m for m in YB171.manifolds if m.id==id)
    p1 = only(m for m in YB171.manifolds if m.id==3)
    # Kramers–Heisenberg outgoing photon energy uses the incident photon
    # energy plus the difference of the initial and final atomic energies.
    hfs(m,F) = Atom.hyperfine_energy(m.A_hfs,0.,m.two_j,F,1)
    outgoing = omega + line.freq - only(l.freq for l in YB171.lines if l.from_manifold==3 && l.to_manifold==band.manifold) +
               2π*(hfs(p1,3)-hfs(lower,level.two_f))
    k,rotated = auxiliary_recoil_axis(pair)
    incoming_recoil = (OOTPhysics.HBAR*omega/C0).*k
    outgoing_recoil = (-OOTPhysics.HBAR*outgoing/C0).*emission_direction(rng,2rand(rng)-1)
    rotated && (outgoing_recoil = OOTPhysics.to_cooling_frame(outgoing_recoil))
    return (;level,incoming_recoil,outgoing_recoil)
end
