# Included inside OOT. Weak ³P₁ → ³D₂ scattering contributes a loss
# hazard only; a surviving auxiliary scattering event has no recoil
# or state redistribution in this loss-only model.
struct AuxiliaryLossBand
    omega::Float64
    dipoles::NTuple{3,Matrix{Float64}}
end

struct AuxiliaryLossModel
    bands::Vector{AuxiliaryLossBand}
    linewidth::Float64
    branching::Float64
end

function auxiliary_loss_model(atom=YB171)
    line = only(l for l in atom.lines if l.from_manifold==3 && l.to_manifold==7)
    decay = filter(l -> l.to_manifold==line.to_manifold,atom.lines)
    linewidth = sum(l->l.decay_rate,decay)
    branching = only(l.decay_rate for l in decay if l.from_manifold==4)/linewidth
    bands = Dict{Float64,AuxiliaryLossBand}()
    for edge in atom.transitions
        edge.line_id == line.id || continue
        lower,upper = atom.states[edge.from_id],atom.states[edge.to_id]
        lower.two_f == 3 || continue
        F,Fp = lower.two_f//2,upper.two_f//2
        m,mp = lower.two_mf//2,upper.two_mf//2
        omega = line.freq+2π*(upper.energy-lower.energy)
        band = get!(bands,omega) do
            AuxiliaryLossBand(omega,ntuple(_->zeros(Int(2Fp+1),4),3))
        end
        reduced = sqrt(PolarizabilityExplorer.hyperfine_dipole2(line,lower,upper,atom.two_i//2))
        threej = Float64(PolarizabilityExplorer.wigner3j(Fp,1,F,-mp,edge.q,m))
        band.dipoles[edge.q+2][Int(Fp-mp+1),Int(F-m+1)] =
            (-1)^Int(Fp-mp)*reduced*threej
    end
    return AuxiliaryLossModel(sort!(collect(values(bands));by=b->b.omega),linewidth,branching)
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
    polarization = map(u->dot(u,field),LAB_SPHERICAL)
    return omega,polarization
end

"""Positive scattering-rate operator on ³P₁ F=3/2 (s⁻¹).

Use the bare hyperfine detunings and total recorded ³D₂ linewidth. Pair
fields interfere coherently, while rates add across mutually incoherent pairs.
The weak-excitation expression omits auxiliary saturation, recoil, and
auxiliary Doppler and Stark corrections to the detuning.
"""
function auxiliary_scattering_operator(model, pairs, position)
    result = zeros(ComplexF64,4,4)
    for pair in pairs
        omega,polarization = auxiliary_light(pair,position)
        for band in model.bands
            dipole = sum(p*D for (p,D) in zip(polarization,band.dipoles))
            omega_rabi_squared = 2/(C0*OOTPhysics.EPS0*OOTPhysics.HBAR^2)
            coefficient = omega_rabi_squared*model.linewidth /
                          (model.linewidth^2+4*(omega-band.omega)^2)
            result .+= coefficient .* (dipole'*dipole)
        end
    end
    return Hermitian(result)
end

auxiliary_loss_probability(hazard) = -expm1(-hazard)
