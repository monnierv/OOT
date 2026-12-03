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
const LAB_SPHERICAL = (ComplexF64[1,-im,0]/sqrt(2), ComplexF64[0,0,1],
                       ComplexF64[-1,-im,0]/sqrt(2))

function cooling_dipole(laser)
    helicity = laser.polarization === RIGHT_CIRCULAR ? 1 : -1
    # Right-handed transverse frame around the positive Cartesian axis.
    u = LAB_AXES[mod1(laser.axis+1,3)]
    v = LAB_AXES[mod1(laser.axis+2,3)]
    polarization = (collect(u) + im*helicity*collect(v))/sqrt(2)
    return sum(dot(b,polarization)*D for (b,D) in zip(LAB_SPHERICAL,LAB_DIPOLES))
end

struct LocalPumping{N}
    dipoles::NTuple{N,Matrix{ComplexF64}}
end
LocalPumping(beams) = LocalPumping(map(cooling_dipole,beams))

function local_stark_hamiltonians(position, trap)
    Hg, He = zeros(ComplexF64,2,2), zeros(ComplexF64,4,4)
    isnothing(trap) && return Hg,He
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
function local_optical_operators(config, dressed, velocity, position=(0.,0.,0.))
    g,e = dressed
    Γ = OpticalPumping.GAMMA
    return map(config.molasses_lasers,config.pumping.dipoles) do laser, D
        delta = 2π*(laser.frequency-resonance) -
                (2π*laser.frequency/C0)*laser.direction*velocity[laser.axis]
        scale = sqrt((Γ/2)*laser.intensity*beam_envelope(laser,position)/cooling_saturation_intensity)
        A = e.vectors' * D * g.vectors
        for j in axes(A,2), i in axes(A,1)
            A[i,j] *= scale / hypot(1,2*(delta-e.values[i]+g.values[j])/Γ)
        end
        e.vectors * A * g.vectors'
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

function sample_quantum_jump(rng, H, jumps, psi, remaining)
    evolution = no_jump_propagator(H,jumps)
    threshold = rand(rng)
    end_state = propagate_no_jump(evolution,psi,remaining)
    if sum(abs2,end_state) >= threshold
        return remaining,end_state/norm(end_state),0,end_state/norm(end_state)
    end
    lo,hi = 0.0,remaining
    for _ in 1:25
        mid = (lo+hi)/2
        if sum(abs2,propagate_no_jump(evolution,psi,mid)) >= threshold
            lo = mid
        else
            hi = mid
        end
    end
    at_jump = propagate_no_jump(evolution,psi,hi)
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

function stark_derivatives(position,trap; dx=1e-7)
    return ntuple(3) do axis
        offset = dx .* LAB_AXES[axis]
        plus = local_stark_hamiltonians(position .+ offset,trap)
        minus = local_stark_hamiltonians(position .- offset,trap)
        map((a,b)->(a-b)/(2dx),plus,minus)
    end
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

function local_pumping_step(position,momentum,psi,config,rng; duration=config.time_step)
    # Optical coefficients and force derivatives are frozen at the start of
    # the mechanical step; Doppler shifts are refreshed after each recoil.
    H = local_stark_hamiltonians(position,config.trap)
    dressed = map(A -> eigen(Hermitian(A)),H)
    derivatives = config.occupied_force ? stark_derivatives(position,config.trap) : nothing
    gravity = (config.mass*config.gravity,0.,0.)
    remaining = duration
    spontaneous = stimulated = 0
    excited_dwell = hazard = 0.0
    shelf_density = isnothing(config.repumper) ? nothing : zeros(ComplexF64,4,4)
    scattering = isnothing(config.auxiliary_loss) ? nothing :
        auxiliary_scattering_operator(config.auxiliary_loss,config.trap.pairs,position)
    while remaining > 0
        excited = length(psi)==4
        A = local_optical_operators(config,dressed,momentum ./ config.mass,position)
        induced = excited && config.stimulated_emission ? map(adjoint,A) : ()
        jumps = excited ? (induced...,SPONTANEOUS_OPERATORS...) : A
        dt,next,index,before_jump = sample_quantum_jump(rng,H[excited ? 2 : 1],jumps,psi,remaining)
        if excited
            excited_dwell += dt
            if !isnothing(scattering)
                rate = (real(dot(psi,scattering*psi)) + real(dot(before_jump,scattering*before_jump)))/2
                hazard += config.auxiliary_loss.branching * max(0.0,rate) * dt
                if !isnothing(shelf_density)
                    shelf_density .+= (dt/2) .* (psi*psi' + before_jump*before_jump')
                end
            end
        end
        f = spinor_force(psi,derivatives,gravity)
        f_end = spinor_force(before_jump,derivatives,gravity)
        position = map((x,p,u)->x+(p+u*dt/2)*dt/config.mass,position,momentum,f)
        momentum = map((p,u,v)->p+(u+v)*dt/2,momentum,f,f_end)
        psi = next
        remaining -= dt
        iszero(index) && break
        if excited && index > length(induced)
            spontaneous += 1
            direction = emission_direction(rng,2rand(rng)-1)
            momentum = map((p,u)->p-HPLANCK/molasses_wavelength*u,momentum,direction)
        else
            stimulated += excited
            laser = config.molasses_lasers[index]
            recoil = (excited ? -1 : 1)*HPLANCK*laser.frequency/C0*laser.direction
            momentum = Base.setindex(momentum,momentum[laser.axis]+recoil,laser.axis)
        end
    end
    return position,momentum,psi,spontaneous,stimulated,excited_dwell,hazard,shelf_density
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
    A = local_optical_operators(config,map(h->eigen(Hermitian(h)),H),velocity,position)
    emission = config.stimulated_emission ? map(adjoint,A) : ()
    G = lindblad_generator(H,(A,(emission...,SPONTANEOUS_OPERATORS...)))
    ρg,ρe = lindblad_stationary(G)
    force = zeros(3)
    stimulated = 0.
    for (i,(laser,a)) in enumerate(zip(config.molasses_lasers,A))
        absorption = real(tr(a*ρg*a'))
        induced = config.stimulated_emission ? real(tr(emission[i]*ρe*a)) : 0.0
        stimulated += induced
        force[laser.axis] += HPLANCK*laser.frequency/C0*laser.direction*(absorption-induced)
    end
    return (; force=Tuple(force), stimulated, spontaneous=OpticalPumping.GAMMA*real(tr(ρe)),
            densities=(ρg,ρe))
end
