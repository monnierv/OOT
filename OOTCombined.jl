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
const DISPLACED_TONE_OFFSETS_HZ = map(f->(f-5e6,f+5e6),OOTPhysics.PAIR_OFFSETS_HZ)

function displaced_operators(pairs,wavelength,power,waist,separation; helicities=(-1,-1,-1))
    all(isfinite,(wavelength,power,waist,separation)) && wavelength>0 && power>=0 &&
        waist>0 && separation>=0 || throw(ArgumentError("invalid displaced optical parameters"))
    length(helicities)==length(pairs) && all(h->abs(h)==1,helicities) ||
        throw(ArgumentError("each displaced pair must have helicity ±1"))
    offsets=collect(Iterators.flatten(DISPLACED_TONE_OFFSETS_HZ))
    carriers=[OOTPhysics.C0/wavelength+f for f in offsets]
    independent=sort!([carriers;[OOTPhysics.C0/p.beam.wavelength for p in pairs]])
    minimum(diff(independent))>=4.99e6 ||
        throw(ArgumentError("combined auxiliary carriers must be separated by at least 5 MHz"))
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
        # E ∝ u + i h v in the validated displaced geometry.
        jones=OOTPhysics.to_grating_frame((u .- (im*helicity).*v)./sqrt(2))
        polarization=map(b->dot(b,jones),LAB_SPHERICAL)
        (;u,v,k,omega=2π*carriers[j],polarization,offset=(isodd(j) ? 1 : -1)*separation/2,
          peak,falloff=2/waist^2,scalar_vector,tensor)
    end |> Tuple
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
