# Included inside OOT. Spinors are stored in a fixed laboratory representation,
# but resonance frequencies and strengths are evaluated in the shared local
# Stark eigenbases. No basis-index transport or random relabeling is used.
const GROUND_SPIN = (ComplexF64[0 1; 1 0]/2, ComplexF64[0 -im; im 0]/2,
                     ComplexF64[1 0; 0 -1]/2)
const LAB_DIPOLES = let matrices = ntuple(_ -> zeros(ComplexF64,4,2),3)
    for line in OpticalPumping.E1_TRANSITIONS
        # The spin matrices use descending magnetic projections.
        matrices[line.q+2][6-Int(line.excited), 2-Int(line.ground)] = line.amplitude
    end
    matrices
end
const LAB_AXES = ((1.,0.,0.), (0.,1.,0.), (0.,0.,1.))
# Orthonormal polarization basis ordered by absorbed Δm = -1, 0, +1.
# The projections use dot(basis, envelope) with E(t) = Re(envelope exp(-iωt)).
const LAB_SPHERICAL = (ComplexF64[1,-im,0]/sqrt(2), ComplexF64[0,0,1],
                       ComplexF64[-1,-im,0]/sqrt(2))

function cooling_dipole(laser; transverse=false)
    polarization = cooling_jones(laser; transverse)
    return sum(dot(b,polarization)*D for (b,D) in zip(LAB_SPHERICAL,LAB_DIPOLES))
end

function cooling_jones(laser; transverse=false)
    isnothing(laser.jones) || return collect(transverse ? OOTPhysics.to_grating_frame(laser.jones) : laser.jones)
    helicity = laser.polarization === RIGHT_CIRCULAR ? 1 : -1
    # Helicity is referenced to the stored positive axis for both beam directions.
    # +1 uses u+i v (σ⁺ about that axis), with v = axis × u.
    a = collect(laser.propagation_axis)
    transverse && (a = collect(OOTPhysics.to_grating_frame(a)))
    arbitrary = LAB_AXES[mod1(laser.axis+1,3)]
    if abs(dot(a,arbitrary))>0.95
        arbitrary = LAB_AXES[argmin(abs.(a))]
    end
    u = normalize(collect(arbitrary)-dot(a,arbitrary)*a)
    v = cross(a,u)
    return (u + im*helicity*v)/sqrt(2)
end

struct LocalPumping{N}
    dipoles::NTuple{N,Matrix{ComplexF64}}
end
LocalPumping(beams; transverse=false) = LocalPumping(map(l->cooling_dipole(l;transverse),beams))

function local_stark_hamiltonians(position, trap)
    Hg, He = zeros(ComplexF64,2,2), zeros(ComplexF64,4,4)
    isnothing(trap) && return Hg,He
    if !isnothing(trap.pair_responses)
        H = transverse_hamiltonians(trap.pairs,angled_responses(trap.pair_responses),position,has_tensor(trap))
        add_displaced_hamiltonians!(H,displaced_responses(trap.pair_responses),position,has_tensor(trap))
        if !all(iszero,trap.background_field)
            B = OOTPhysics.rotated_gratings(trap.pairs) ?
                OOTPhysics.to_grating_frame(trap.background_field) : trap.background_field
            for (matrix,operators,level) in zip(H,(GROUND_SPIN,COOLING_SPIN),
                                                (OOTPhysics.DEFAULT_GROUND,trap.excited))
                scale = level.gF*OOTPhysics.MU_B/OOTPhysics.HBAR
                for i in 1:3
                    matrix .+= (scale*B[i]) .* operators[i]
                end
            end
        end
        return H
    end
    ground = OOTPhysics.DEFAULT_GROUND
    sample = OOTPhysics.evaluate(trap.pairs,ground,trap.excited,position...)
    for (H,spin,level,field,alpha) in ((Hg,GROUND_SPIN,ground,sample.ground.field,trap.ground_scalar),
                                       (He,COOLING_SPIN,trap.excited,sample.excited.field,trap.excited_scalar))
        scalar = -alpha * sample.intensity / (2C0*OOTPhysics.EPS0*OOTPhysics.HBAR)
        for i in axes(H,1)
            H[i,i] = scalar
        end
        for i in 1:3
            H .+= (level.gF*OOTPhysics.MU_B/OOTPhysics.HBAR*field[i]) .* spin[i]
        end
    end
    has_tensor(trap) && (He .+= tensor_hamiltonian(position,trap))
    return Hg,He
end

# Incoherent beams, no optical coherence between manifolds. A beam has
# one jump operator per direction, with each dressed dipole matrix element
# weighted by the square root of its Lorentzian rate. This partially secular
# model retains interference between unresolved internal channels and is
# basis invariant at exact degeneracy. Resolved coherences precess under H.
function cooling_detuning(laser,velocity)
    return 2π*(laser.frequency-resonance) -
           (2π*laser.frequency/C0)*dot(laser_direction(laser),velocity)
end

function dressed_beam_operator!(laser,dressed,dipole,delta,position)
    g,e = dressed
    Γ = OpticalPumping.GAMMA
    scale = sqrt((Γ/2)*laser.intensity*beam_envelope(laser,position)/cooling_saturation_intensity)
    for j in axes(dipole,2), i in axes(dipole,1)
        dipole[i,j] *= scale / hypot(1,2*(delta-e.values[i]+g.values[j])/Γ)
    end
    return e.vectors * dipole * g.vectors'
end

function local_optical_operators(config, dressed, velocity, position=(0.,0.,0.))
    g,e = dressed
    return map(config.molasses_lasers,config.pumping.dipoles) do laser, D
        dressed_beam_operator!(laser,dressed,e.vectors'*D*g.vectors,cooling_detuning(laser,velocity),position)
    end
end

const SPONTANEOUS_OPERATORS = map(D -> sqrt(OpticalPumping.GAMMA)*Matrix(D'),LAB_DIPOLES)

function no_jump_propagator(H, jumps)
    loss = sum(L'*L for L in jumps)
    generator = -im*H - loss/2
    values, vectors = eigen(generator)
    inverse = cond(vectors) < 1e6 ? inv(vectors) : nothing
    return (; generator,values,vectors,inverse)
end

function propagate_no_jump(evolution, psi, dt)
    isnothing(evolution.inverse) && return exp(dt*evolution.generator)*psi
    return evolution.vectors * (exp.(dt .* evolution.values) .* (evolution.inverse*psi))
end

function cached_amplitudes(evolution,psi,::Val{N}) where N
    vectors = ntuple(j->ntuple(i->evolution.vectors[i,j],Val(N)),Val(N))
    coeff = Tuple(evolution.inverse*psi)
    frequencies = Tuple(evolution.values)
    return function (t)
        weights = ntuple(j->exp(t*frequencies[j])*coeff[j],Val(N))
        ntuple(i->sum(ntuple(j->vectors[j][i]*weights[j],Val(N))),Val(N))
    end
end

function sample_quantum_jump(rng, H::AbstractMatrix, jumps, psi, remaining)
    return sample_quantum_jump(rng,no_jump_propagator(H,jumps),jumps,psi,remaining)
end

function sample_quantum_jump(rng, evolution, jumps, psi, remaining)
    # The same propagator can be reused when both the field and laser detunings
    # are fixed. Cache the wavefunction's modal coefficients during each search.
    evolve = if isnothing(evolution.inverse)
        t->exp(t*evolution.generator)*psi
    else
        cached_amplitudes(evolution,psi,Val(length(psi)))
    end
    threshold = rand(rng)
    end_state = evolve(remaining)
    if sum(abs2,end_state) >= threshold
        normalized = collect(end_state)./norm(end_state)
        return remaining,normalized,0,normalized
    end
    lo,hi = 0.0,remaining
    for _ in 1:25
        mid = (lo+hi)/2
        if sum(abs2,evolve(mid)) >= threshold
            lo = mid
        else
            hi = mid
        end
    end
    at_jump = collect(evolve(hi))
    products = map(L -> L*at_jump,jumps)
    weights = map(p -> sum(abs2,p),products)
    selector = rand(rng)*sum(weights)
    index = findlast(>(0),weights)
    for i in eachindex(weights)
        selector -= weights[i]
        if selector < 0
            index = i
            break
        end
    end
    return hi,products[index]/norm(products[index]),index,at_jump/norm(at_jump)
end

function stark_derivatives(position,trap; dx=1e-7, hamiltonians=local_stark_hamiltonians)
    rotated = !isnothing(trap) && OOTPhysics.rotated_gratings(trap.pairs)
    axes = rotated ? map(OOTPhysics.to_cooling_frame,LAB_AXES) : LAB_AXES
    derivatives = ntuple(3) do axis
        offset = dx .* axes[axis]
        plus = hamiltonians(position .+ offset,trap)
        minus = hamiltonians(position .- offset,trap)
        map((a,b)->(a-b)/(2dx),plus,minus)
    end
    rotated || return derivatives
    # Keep the same physical finite-difference stencil, then express the
    # derivative vector in cooling coordinates.
    return ntuple(i -> ntuple(m -> sum(j -> axes[j][i]*derivatives[j][m],1:3),2),3)
end

function spinor_force(psi, derivatives, gravity)
    isnothing(derivatives) && return gravity
    manifold = length(psi)==2 ? 1 : 2
    return gravity .+ map(d -> -OOTPhysics.HBAR*real(dot(psi,d[manifold]*psi)),derivatives)
end

function lab_spinor(state)
    excited = state > 2
    psi = zeros(ComplexF64,excited ? 4 : 2)
    psi[(excited ? 7 : 3)-state] = 1
    return psi
end

function spin_populations(psi)
    p = reverse(abs2.(psi))
    return length(psi)==2 ? (p...,0.,0.,0.,0.) : (0.,0.,p...)
end

function local_scattering_recoil(rng,lasers,excited,index,induced_count)
    if excited && index>induced_count
        return (-HPLANCK/molasses_wavelength) .* emission_direction(rng,2rand(rng)-1)
    end
    laser = lasers[index]
    recoil = (excited ? -1 : 1)*HPLANCK*laser.frequency/C0
    return recoil .* laser_direction(laser)
end

function advance_motion(position,momentum,force_start,force_end,dt,mass)
    position = map((x,p,f)->x+(p+f*dt/2)*dt/mass,position,momentum,force_start)
    momentum = map((p,u,v)->p+(u+v)*dt/2,momentum,force_start,force_end)
    return position,momentum
end

function local_pumping_step(position,momentum,psi,config,rng; duration=config.time_step,stats=nothing)
    # Optical coefficients and force derivatives are frozen at the start of
    # the mechanical step; Doppler shifts are refreshed after each recoil.
    optical_position = position
    H = local_stark_hamiltonians(position,config.trap)
    dressed = map(A -> eigen(Hermitian(A)),H)
    derivatives = config.occupied_force ? stark_derivatives(position,config.trap) : nothing
    gravity = config.mass .* gravity_vector(config)
    remaining = duration
    spontaneous = stimulated = 0
    excited_dwell = hazard = 0.0
    shelf_density = isnothing(config.auxiliary_loss) ? nothing : zeros(ComplexF64,4,4)
    sources=isnothing(config.auxiliary_loss) ? () : auxiliary_sources(config.trap)
    scattering = isnothing(config.auxiliary_loss) ? nothing :
        auxiliary_scattering_operator(config.auxiliary_loss,sources,position)
    auxiliary_jump = isnothing(stats) ? nothing : sqrt(scattering)
    # Hazard mode integrates the rate into the dark ³P₀ and ³P₂ manifolds.
    dark_scattering = isnothing(config.auxiliary_loss) || !isnothing(stats) ? nothing :
        auxiliary_scattering_operator(config.auxiliary_loss,sources,position;weight=dark_branching)
    dark = nothing
    while remaining > 0
        excited = length(psi)==4
        A = local_optical_operators(config,dressed,momentum ./ config.mass,position)
        induced = excited && config.stimulated_emission ? map(adjoint,A) : ()
        cooling_jumps = excited ? (induced...,SPONTANEOUS_OPERATORS...) : A
        jumps = excited && !isnothing(auxiliary_jump) ? (cooling_jumps...,auxiliary_jump) : cooling_jumps
        dt,next,index,before_jump = sample_quantum_jump(rng,H[excited ? 2 : 1],jumps,psi,remaining)
        if excited
            excited_dwell += dt
            if !isnothing(scattering)
                rate = (real(dot(psi,scattering*psi)) + real(dot(before_jump,scattering*before_jump)))/2
                if isnothing(stats)
                    dark_rate = (real(dot(psi,dark_scattering*psi)) + real(dot(before_jump,dark_scattering*before_jump)))/2
                    hazard += max(0.0,dark_rate) * dt
                else
                    stats.expected += max(0.,rate)*dt
                end
                if !isnothing(shelf_density) && isnothing(stats)
                    shelf_density .+= (dt/2) .* (psi*psi' + before_jump*before_jump')
                end
            end
        end
        f = spinor_force(psi,derivatives,gravity)
        f_end = spinor_force(before_jump,derivatives,gravity)
        position,momentum = advance_motion(position,momentum,f,f_end,dt,config.mass)
        psi = next
        remaining -= dt
        iszero(index) && break
        if index>length(cooling_jumps)
            event = auxiliary_decay_event(rng,config.auxiliary_loss,sources,optical_position,before_jump)
            stats.events += 1
            stats.aux_recoil_energy += (sum(abs2,event.incoming_recoil)+sum(abs2,event.outgoing_recoil))/(2config.mass)
            momentum = momentum .+ event.incoming_recoil .+ event.outgoing_recoil
            level = event.level
            if level.manifold in DARK_MANIFOLDS
                stats.shelved += 1
                level.manifold===:P2 ? (stats.shelved_p2 += 1) : (stats.shelved_p0 += 1)
            else
                stats.returned += 1
                if level.two_f==3
                    psi = lab_spinor(3+(level.two_m+3)÷2)
                    continue
                end
            end
            dark = (level,remaining)
            psi = ComplexF64[]
            break
        end
        spontaneous += excited && index>length(induced)
        stimulated += excited && index<=length(induced)
        recoil = local_scattering_recoil(rng,config.molasses_lasers,excited,index,length(induced))
        if config.geometry in (:transverse,:combined) && excited && index>length(induced)
            recoil = OOTPhysics.to_cooling_frame(recoil)
        end
        momentum = momentum .+ recoil
    end
    return position,momentum,psi,spontaneous,stimulated,excited_dwell,hazard,shelf_density,dark
end

function lindblad_generator(H,jumps)
    n = (size(H[1],1),size(H[2],1))
    blocks = (1:n[1]^2,n[1]^2+1:sum(abs2,n))
    G = zeros(ComplexF64,last(blocks[2]),last(blocks[2]))
    for i in 1:2
        A = H[i]
        id = Matrix{ComplexF64}(I,n[i],n[i])
        loss = sum(L'*L for L in jumps[i])
        G[blocks[i],blocks[i]] .= -im*(kron(id,A)-kron(transpose(A),id)) -
                                  (kron(id,loss)+kron(transpose(loss),id))/2
        for L in jumps[i]
            G[blocks[3-i],blocks[i]] .+= kron(conj(L),L)
        end
    end
    return G
end

function lindblad_stationary(G)
    blocks = (1:4,5:20)
    initial = vcat(vec(Matrix{ComplexF64}(I,2,2)/2),zeros(ComplexF64,16))
    scale = max(norm(G,Inf),1.)
    right,left = nullspace(G/scale),nullspace(G'/scale)
    stationary = right*((left'*right) \ (left'*initial))
    return ntuple(i->reshape(stationary[blocks[i]],2i,2i),2)
end

function dressed_stationary(config,position,velocity)
    H = local_stark_hamiltonians(position,config.trap)
    return dressed_stationary(config,position,velocity,H,map(h->eigen(Hermitian(h)),H))
end

function dressed_stationary(config,position,velocity,H,dressed)
    A = local_optical_operators(config,dressed,velocity,position)
    emission = config.stimulated_emission ? map(adjoint,A) : ()
    G = lindblad_generator(H,(A,(emission...,SPONTANEOUS_OPERATORS...)))
    ρg,ρe = lindblad_stationary(G)
    force = zeros(3)
    stimulated = 0.
    for (i,(laser,a)) in enumerate(zip(config.molasses_lasers,A))
        absorption = real(tr(a*ρg*a'))
        induced = config.stimulated_emission ? real(tr(emission[i]*ρe*a)) : 0.0
        stimulated += induced
        force .+= (HPLANCK*laser.frequency/C0*(absorption-induced)) .* laser_direction(laser)
    end
    return (; force=Tuple(force), stimulated, spontaneous=OpticalPumping.GAMMA*real(tr(ρe)),
            densities=(ρg,ρe))
end
