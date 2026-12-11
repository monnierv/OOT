struct CombinedResponses{A,D}
    angled::A
    displaced::D
end

angled_responses(responses) = responses
angled_responses(responses::CombinedResponses) = responses.angled
displaced_responses(responses) = ()
displaced_responses(responses::CombinedResponses) = responses.displaced

# Incoherent displaced auxiliary carriers, in the same grating-frame spin basis
# as the coherent angled pairs. Store the Hamiltonian per unit local intensity.
# Tones sit at ±Δ about each 20 MHz-spaced angled carrier. Δ = 20/3 MHz puts all
# nine carriers on a uniform 6.67 MHz grid, the largest minimum beat note
# available without moving the angled offsets. Cross terms are dropped as
# time-averaged, which requires every beat to exceed the light shifts.
const DISPLACED_TONE_DETUNING_HZ = 20e6/3
const DISPLACED_TONE_OFFSETS_HZ = map(f->(f-DISPLACED_TONE_DETUNING_HZ,f+DISPLACED_TONE_DETUNING_HZ),
                                     OOTPhysics.PAIR_OFFSETS_HZ)
const MIN_CARRIER_SEPARATION_HZ = 0.99*DISPLACED_TONE_DETUNING_HZ

# `helicities[i] = h` gives the tone at +separation/2 (along the grating axis u)
# the Jones vector (u + i h v)/√2 and the tone at -separation/2 (u - i h v)/√2,
# with v = k × u. Here (u + i v)/√2 is σ⁺ about the propagation direction k.
function displaced_operators(pairs,wavelength,power,waist,separation; helicities=(-1,-1,-1))
    all(isfinite,(wavelength,power,waist,separation)) && wavelength>0 && power>=0 &&
        waist>0 && separation>=0 || throw(ArgumentError("invalid displaced optical parameters"))
    length(helicities)==length(pairs) && all(h->abs(h)==1,helicities) ||
        throw(ArgumentError("each displaced pair must have helicity ±1"))
    offsets=collect(Iterators.flatten(DISPLACED_TONE_OFFSETS_HZ))
    carriers=[OOTPhysics.C0/wavelength+f for f in offsets]
    independent=sort!([carriers;[OOTPhysics.C0/p.beam.wavelength for p in pairs]])
    minimum(diff(independent))>=MIN_CARRIER_SEPARATION_HZ ||
        throw(ArgumentError("combined auxiliary carriers must be separated by at least $(round(MIN_CARRIER_SEPARATION_HZ/1e6,digits=2)) MHz"))
    peak=2power/(length(carriers)*π*waist^2)
    R=OOTPhysics.TRANSVERSE_Q
    scale=-1/(2OOTPhysics.C0*OOTPhysics.EPS0*OOTPhysics.HBAR)
    map(1:length(carriers)) do j
        pair_index=(j+1)÷2
        pair=pairs[pair_index]
        k=Tuple(normalize(collect(pair.propagation)))
        u=Tuple(normalize(collect(pair.grating)))
        v=Tuple(cross(collect(k),collect(u)))
        k_spin=OOTPhysics.to_grating_frame(k)
        k_column=collect(k)
        Q=R*(I/6-k_column*k_column'/2)*R'
        λ=OOTPhysics.C0/carriers[j]
        helicity=helicities[pair_index]*(isodd(j) ? -1 : 1)
        scalar_vector=ntuple(2) do m
            model=(GROUND_POLARIZABILITY_MODEL,COOLING_VECTOR_TENSOR_MODEL)[m]
            alpha=PolarizabilityExplorer.polarizabilities(model,λ*1e9)
            all(isfinite,values(alpha)) || throw(ArgumentError("displaced tone lies inside resonance exclusion"))
            spin=(GROUND_SPIN,COOLING_SPIN)[m]
            F=(0.5,1.5)[m]
            vector=helicity*alpha.vector*OOTPhysics.vector_stark_scale(F)/(2OOTPhysics.HBAR)
            H=Matrix{ComplexF64}(scale*alpha.scalar*I,2m,2m)
            H .+= vector.*sum(k_spin[i]*spin[i] for i in 1:3)
            H
        end
        alpha_e=PolarizabilityExplorer.polarizabilities(COOLING_VECTOR_TENSOR_MODEL,λ*1e9)
        tensor=scale*alpha_e.tensor.*sum(Q[i,l]*SPIN_QUADRUPOLES[i,l] for i in 1:3,l in 1:3)
        # This tone has E ∝ u - i·helicity·v, so i(E*×E) = +helicity·I·k̂. That is
        # the sign of the vector term above. helicity = +1 is σ⁻ about k̂.
        jones=OOTPhysics.to_grating_frame((u .- (im*helicity).*v)./sqrt(2))
        polarization=map(b->dot(b,jones),LAB_SPHERICAL)
        (;u,v,k,omega=2π*carriers[j],polarization,offset=(isodd(j) ? 1 : -1)*separation/2,
          peak,falloff=2/waist^2,scalar_vector,tensor)
    end |> Tuple
end

"""Diagonal of the excited-state vector-Stark gradient along the Cartesian cooling axes.

Element i is ûᵢ·∇S·ûᵢ (rad/s/m per unit F), where S is the coefficient of F in the
excited Hamiltonian. It includes the angled pairs, the displaced tones and any
background field. Scalar and tensor terms drop out of the projection because
Tr(Fⱼ) = Tr({F_a,F_b}Fⱼ) = 0.
"""
function vector_gradient_diagonal(trap; position=(0.,0.,0.))
    derivatives = stark_derivatives(position,trap)
    S = COOLING_SPIN
    # Rows: spin component in the Hamiltonian basis. Columns: cooling-frame derivative.
    G = [real(tr(derivatives[i][2]*S[j]))/real(tr(S[j]*S[j])) for j in 1:3, i in 1:3]
    OOTPhysics.rotated_gratings(trap.pairs) && (G = OOTPhysics.TRANSVERSE_Q'*G)
    return ntuple(i->G[i,i],3)
end

"""Six Cartesian cooling beams with restoring helicities for red detuning.

This applies the `transverse_lasers` rule to the full combined field. Each pair
has the same helicity about its own propagation direction, and the forward beam
(along +axis) is σ^sign(g) about that axis, with g = ûᵢ·∇S·ûᵢ.
"""
function gradient_helicity_lasers(trap,detuning,intensity,waist)
    g = vector_gradient_diagonal(trap)
    return ntuple(6) do i
        axis = (i+1)÷2
        sign = isodd(i) ? 1 : -1
        helicity = (g[axis] < 0 ? -1 : 1)*sign
        LaserParams(resonance+detuning,intensity,sign,
            helicity==1 ? RIGHT_CIRCULAR : LEFT_CIRCULAR;axis,waist)
    end
end

function add_displaced_hamiltonians!(H,beams,r,tensor)
    for beam in beams
        x=dot(beam.u,r)-beam.offset
        y=dot(beam.v,r)
        intensity=beam.peak*exp(-beam.falloff*(x*x+y*y))
        H[1] .+= intensity.*beam.scalar_vector[1]
        H[2] .+= intensity.*beam.scalar_vector[2]
        tensor && (H[2] .+= intensity.*beam.tensor)
    end
    return H
end
