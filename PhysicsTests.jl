using Test
using LinearAlgebra
using Random

include("OOT.jl")
using .OOT
using .OpticalPhysics

@testset "Transverse Cartesian cooling frame" begin
    P = OOT.OOTPhysics
    Q = P.TRANSVERSE_Q
    @test Q' * Q ≈ Matrix{Float64}(I,3,3)
    @test det(Q) ≈ 1
    c = initialize_oot(;geometry=:transverse,gravity=-9.81)
    @test map(l->l.propagation_axis,c.molasses_lasers) ==
          (P.X_AXIS,P.X_AXIS,P.Y_AXIS,P.Y_AXIS,P.Z_AXIS,P.Z_AXIS)
    @test collect(OOT.gravity_vector(c)) ≈ Q' * [-9.81,0.,0.]
    trap = c.trap
    old_pairs = map(trap.pairs) do pair
        i = P.grating_index(pair)
        P.MirroredBeamPair(pair.beam,P.TRANSVERSE_AXES[i],P.TRANSVERSE_BISECTORS[i]./sqrt(2),pair.center)
    end
    r = (7e-6,11e-6,-9e-6)
    r_new = P.to_cooling_frame(r)
    for (a,b) in zip(old_pairs,trap.pairs)
        @test all(isapprox.(collect.(P.beam_geometry(b).directions),map(v->Q'*collect(v),P.beam_geometry(a).directions)))
        @test all(isapprox.(collect.(P.beam_geometry(b).polarizations),map(v->Q'*collect(v),P.beam_geometry(a).polarizations)))
        @test P.pair_spin(a,r...).intensity ≈ P.pair_spin(b,r_new...).intensity
    end
    g,e = P.DEFAULT_GROUND,trap.excited
    a = P.evaluate(old_pairs,g,e,r...;pair_responses=trap.pair_responses).excited
    b = P.evaluate(trap.pairs,g,e,r_new...;pair_responses=trap.pair_responses).excited
    G(f) = hcat(collect.((f.field_gradx,f.field_grady,f.field_gradz))...)
    @test collect(b.field) ≈ Q' * collect(a.field)
    @test G(b) ≈ Q' * G(a) * Q
    old_H = OOT.transverse_hamiltonians(old_pairs,trap.pair_responses,r,true)
    new_H = OOT.local_stark_hamiltonians(r_new,trap)
    @test all(isapprox.(new_H,old_H))
    old_loss = OOT.auxiliary_scattering_operator(OOT.auxiliary_loss_model(),old_pairs,r)
    @test OOT.auxiliary_scattering_operator(OOT.auxiliary_loss_model(),trap.pairs,r_new) ≈ old_loss
end

@testset "Circular Stark shift agrees with explicit E1 perturbation theory" begin
    P = OOT.OOTPhysics
    explorer = OOT.PolarizabilityExplorer
    model = OOT.COOLING_VECTOR_TENSOR_MODEL
    line = only(l for l in OOT.YB171.lines if l.from_manifold==3 && l.to_manifold==7)
    channel = only(t for t in model.terms if t.line_id==line.id && t.Fp==5//2)
    isolated = merge(model,(;terms=(channel,),vector=filter(t->t.omega==channel.omega,model.vector)))
    wavelength = OOT.TRANSVERSE_WAVELENGTH
    alpha = explorer.polarizabilities(isolated,1e9*wavelength)
    ground = (;scalar=0.,vector=0.,tensor=0.)
    origin = (0.,0.,0.)
    omega = 2π*P.C0/wavelength
    state = P.DEFAULT_EXCITED
    for q in (-1,1)
        beam = P.BeamPair(;wavelength,half_angle=0.,phase=-q*π/2)
        pair = P.MirroredBeamPair(beam,(1.,0.,0.),(0.,0.,1.),origin)
        optical = P.pair_spin(pair,origin...)
        _,components = OOT.auxiliary_light(pair,origin)
        @test abs2(components[q+2]) ≈ optical.intensity
        @test sum(abs2(components[i]) for i in 1:3 if i!=q+2) < 1e-24*optical.intensity
        # For F=3/2 -> F'=5/2 the stretched transfer has CG²=1. The
        # opposite transfer from that sublevel has CG²=1/10. Divide
        # both by 2F'+1 to convert the reduced line strength.
        strong,weak = channel.d2/6,channel.d2/60
        H = last(OOT.transverse_hamiltonians((pair,),((ground,alpha),),origin,true))
        prefactor = -optical.intensity/(2P.C0*P.EPS0*P.HBAR^2)
        shift(rotating,counter) = prefactor*(rotating/(channel.omega-omega)+counter/(channel.omega+omega))
        plus,minus = q==1 ? (strong,weak) : (weak,strong)
        @test real(H[1,1]) ≈ shift(plus,minus) rtol=1e-12
        @test real(H[end,end]) ≈ shift(minus,plus) rtol=1e-12
        field = P.evaluate((pair,),P.DEFAULT_GROUND,state,origin...;pair_responses=((ground,alpha),)).excited.field
        @test 2state.F*state.gF*P.MU_B*field[3]/P.HBAR ≈ real(H[1,1]-H[end,end]) rtol=1e-12
        laser = OOT.LaserParams(OOT.resonance,1.,1,q==1 ? OOT.RIGHT_CIRCULAR : OOT.LEFT_CIRCULAR;axis=3)
        @test OOT.cooling_dipole(laser) ≈ -q .* OOT.LAB_DIPOLES[q+2]
    end
end

@testset "Ytterbium molasses transitions" begin
    config = initialize_oot()
    @test OOT.resonance ≈ 539390405761e3 rtol=2e-15
    @test Set((laser.axis, laser.direction) for laser in config.molasses_lasers) ==
          Set((axis, sign) for axis in 1:3 for sign in (-1, 1))
    @test length(initialize_oot(lasers=config.molasses_lasers[1:2]).molasses_lasers) == 2
    @test_throws ArgumentError initialize_oot(lasers=config.molasses_lasers[1:3])
    @test all(laser -> laser.waist == 5e-3, config.molasses_lasers)
    @test OOT.beam_envelope(first(config.molasses_lasers),(0.,5e-3,0.)) ≈ exp(-2)
    @test all(laser -> laser.intensity == 0.75*OOT.cooling_saturation_intensity, config.molasses_lasers)
    response = local_force_coefficients(config)
    @test norm(response.force) < 1e-35
    @test all(>(0), response.beta)
    @test local_force_coefficients(initialize_oot(beam_intensity=0)).beta == (0.0, 0.0, 0.0)
end

@testset "Three-dimensional motion and recoil" begin
    free = initialize_oot(atom_count=3, beam_intensity=0, total_steps=11, record_interval=5)
    r = simulate(free; rng=Xoshiro(5))
    for j in eachindex(r.positions)
        initial = first(r.trajectories[j])
        momentum = first(r.momentum_history[j])
        @test r.momenta[j] == momentum
        @test collect(r.positions[j]) ≈ collect(initial .+ momentum .* (r.duration / free.mass))
        @test r.times[j][end] ≈ r.duration
    end
    @test r.final.temperature_xyz == r.initial.temperature_xyz

    falling = initialize_oot(atom_count=1, beam_intensity=0, gravity=-9.81,
                             initial_spread=0, initial_temperature=0, total_steps=10)
    r = simulate(falling; rng=Xoshiro(42))
    @test first(only(r.positions)) ≈ falling.gravity * r.duration^2 / 2
    @test first(only(r.momenta)) ≈ falling.mass * falling.gravity * r.duration
    @test only(r.positions)[2:3] == (0.0, 0.0)

    recoil = initialize_oot(time_step=1e-3)
    _, momentum, state = OOT.step((0.0, 0.0, 0.0), (0.0, 0.0, 0.0), 0, recoil, Xoshiro(8))
    @test iszero(state)
    @test norm(momentum) > 0
end

@testset "Mirrored optical trap" begin
    config = initialize_oot(optical_trap=true)
    @test length(config.trap.pairs) == 6
    center = local_force_coefficients(config)
    @test norm(center.force) < 1e-35
    @test all(>(0), center.beta)
    @test isposdef(Symmetric(-(center.position_jacobian + center.position_jacobian') / 2))

    field_off = initialize_oot(optical_trap=true, auxiliary_pairs=())
    @test iszero(local_force_coefficients(field_off).position_jacobian)
    dark = initialize_oot(optical_trap=true, beam_intensity=0.0, atom_count=2, total_steps=10)
    result = simulate(dark; rng=Xoshiro(42))
    @test result.final.kinetic_temperature == result.initial.kinetic_temperature
end

@testset "Optional conservative Stark force" begin
    off = initialize_oot(optical_trap=true, beam_intensity=0.0)
    ground = initialize_oot(optical_trap=true, beam_intensity=0.0, conservative_force=:ground)
    e = OOTPhysics.Manifold(alpha_v=2e-36, gF=0.995, F=1.5, mF=1.5, axis=(0,1,0))
    excited = initialize_oot(optical_trap=true, beam_intensity=0.0, conservative_force=:excited,
                             excited_manifold=e)
    origin = (0.0, 0.0, 0.0)
    @test !OOT.has_conservative_force(off.trap)
    @test local_force_coefficients(ground).force == origin
    potential(y) = OOTPhysics.evaluate(excited.trap.pairs, OOTPhysics.DEFAULT_GROUND,
                                        e, 0.0, y, 0.0).excited.energy
    dy = 1e-9
    force_y = -(potential(dy) - potential(-dy)) / (2dy)
    @test local_force_coefficients(excited).force[2] ≈ force_y rtol=1e-6
    _, momentum, _ = OOT.step(origin, origin, 0, excited, Xoshiro(123))
    @test momentum[2] ≈ force_y * excited.time_step rtol=1e-6
end

@testset "Cross-saturation of cooling beams" begin
    rest = (0.0, 0.0, 0.0)
    config = initialize_oot(detuning=0.0, beam_intensity=OOT.cooling_saturation_intensity)
    rates = OOT.trap_scattering_rates(config.molasses_lasers, rest, rest, config.trap)
    @test all(rate -> rate ≈ OOT.decay_rate / 14, rates)
    laser = first(config.molasses_lasers)
    single = only(OOT.trap_scattering_rates((laser,), rest, rest, config.trap))
    @test single ≈ OOT.decay_rate / 4
    @test sum(rates) < OOT.decay_rate / 2
end

@testset "Residual tensor coupling" begin
    origin = (0.0, 0.0, 0.0)
    config = initialize_oot(optical_trap=true, tensor_polarizability=2.5e-37)
    Q = OOTPhysics.polarization_quadrupole(config.trap.pairs, origin)
    @test abs(tr(Q)) < 1e-8
    @test Q[1,2] ≈ -63660.9162091
    H = OOT.tensor_hamiltonian(origin, config.trap)
    @test ishermitian(H)
    @test maximum(abs, eigvals(Hermitian(H))) / (2π) ≈ 13573.0887929
    no_tensor = initialize_oot(optical_trap=true)
    position = (4e-6, 7e-6, -9e-6)
    velocity = (0.04, -0.03, 0.02)
    lasers = no_tensor.molasses_lasers
    field = OOT.trap_field(position, no_tensor.trap)
    expected = OOT.trap_scattering_rates(lasers, velocity, field, no_tensor.trap)
    dressed = OOT.tensor_scattering_rates(lasers, velocity, OOT.tensor_spectrum(position, no_tensor.trap))
    @test collect(dressed) ≈ collect(expected) rtol=1e-12
end

@testset "Optional state-resolved optical pumping" begin
    P = OOT.OpticalPumping
    origin = (0.0, 0.0, 0.0)
    excited = Int(P.E_PLUS3)+1
    dark = initialize_oot(optical_pumping=true, pumping_basis=:fixed_x, beam_intensity=0.0, time_step=1e-15)
    _, momentum, state = OOT.step(origin,origin,excited,dark,Xoshiro(2))
    @test state == excited
    @test momentum == origin

    lasers = (LaserParams(OOT.resonance, OOT.cooling_saturation_intensity, 1, :right_circular),
              LaserParams(OOT.resonance, 0.0, -1, :left_circular))
    # Starting in the stretched ground state, a transverse recoil and a
    # return to ground in the same step require absorption and spontaneous decay.
    one_step = initialize_oot(; optical_pumping=true, pumping_basis=:fixed_x, lasers)
    ground = Int(P.G_PLUS)+1
    outcomes = [OOT.step(origin,origin,ground,one_step,Xoshiro(seed)) for seed in 1:16]
    @test any(outcomes) do (_, p, state)
        state == ground && !iszero(hypot(p[2],p[3]))
    end
    config = initialize_oot(; optical_pumping=true, pumping_basis=:fixed_x, lasers, atom_count=20, total_steps=100,
                             initial_temperature=0, initial_spread=0)
    result = simulate(config; rng=Xoshiro(171))
    @test all(s -> s in (Int(P.G_PLUS)+1,excited), result.states)
    @test any(s -> s == excited, Iterators.flatten(result.state_history))
    @test_throws ArgumentError initialize_oot(optical_trap=true, optical_pumping=true,
                                               pumping_basis=:fixed_x, tensor_polarizability=3e-37)
end


@testset "Shared local Stark eigenbasis" begin
    origin = (0.,0.,0.)
    config = initialize_oot(optical_pumping=true, optical_trap=true)
    c = local_force_coefficients(config)
    @test isposdef(Symmetric(-c.position_jacobian))
    @test maximum(real,c.eigenvalues) < 0
    @test diag(c.position_jacobian) ≈ fill(c.position_jacobian[1,1],3)
    @test sum(L'*L for L in OOT.SPONTANEOUS_OPERATORS) ≈ OOT.OpticalPumping.GAMMA*I
    # Equal-energy eigensolver rotations must leave the lab jump operators invariant.
    rng = Xoshiro(171)
    basis(n) = Matrix(qr(randn(rng,ComplexF64,n,n)).Q)
    a = OOT.local_optical_operators(config,
        ((values=zeros(2),vectors=Matrix{ComplexF64}(I,2,2)),
         (values=zeros(4),vectors=Matrix{ComplexF64}(I,4,4))),origin)
    b = OOT.local_optical_operators(config,
        ((values=zeros(2),vectors=basis(2)),(values=zeros(4),vectors=basis(4))),origin)
    @test all(isapprox.(a,b;rtol=1e-12))
    tensor = initialize_oot(optical_pumping=true,optical_trap=true,tensor_polarizability=3e-37,
                            ground_scalar_polarizability=1e-39)
    hg,he = OOT.local_stark_hamiltonians(origin,tensor.trap)
    @test abs(hg[1,1]) > 0 && hg[1,1] == hg[2,2]
    @test abs(he[1,2]) > 0
end

@testset "Temporary stimulated-emission switch" begin
    origin = (0.,0.,0.)
    for pumping_basis in (:local,:fixed_x)
        off = initialize_oot(; optical_pumping=true,pumping_basis)
        on = initialize_oot(; optical_pumping=true,pumping_basis,stimulated_emission=true)
        @test OOT.pumping_stationary(off,origin,origin).stimulated == 0
        @test OOT.pumping_stationary(off,origin,origin).spontaneous > 0
        @test OOT.pumping_stationary(on,origin,origin).stimulated > 0
    end
    cfg = initialize_oot(optical_pumping=true,atom_count=2,total_steps=20)
    result = simulate(cfg;rng=Xoshiro(22))
    @test sum(result.emission_counts[1,:]) > 0
    @test iszero(sum(result.emission_counts[2,:]))
end

@testset "Wavelength-derived auxiliary polarizabilities" begin
    explorer = OOT.PolarizabilityExplorer
    model = OOT.COOLING_VECTOR_TENSOR_MODEL
    for (upper,λ) in ((10,458.364),(11,457.749))
        line = only(l for l in OOT.YB171.lines if l.from_manifold==3 && l.to_manifold==upper)
        @test 2π*OOT.C0*1e9/line.freq ≈ λ atol=0.0005
        @test count(t->t.line_id==line.id,model.terms)==2
    end
    config = initialize_oot(optical_trap=true, tensor_enabled=true)
    @test all(p -> p.beam.wavelength == 1479.7e-9, config.trap.pairs)
    response = explorer.polarizabilities(model,1479.7)
    @test config.trap.excited.alpha_v ≈ response.vector
    @test config.trap.tensor_polarizability ≈ response.tensor
    old = initialize_oot(optical_trap=true, auxiliary_wavelength=1000e-9)
    @test all(p -> p.beam.wavelength == 1000e-9, old.trap.pairs)
    @test old.trap.excited.alpha_v ≈ explorer.polarizabilities(model,1000.).vector
    @test old.trap.available_tensor_polarizability > 0
    @test iszero(old.trap.tensor_polarizability)
end

@testset "Auxiliary waist escape cutoff" begin
    config = initialize_oot(optical_trap=true, beam_intensity=0.0, atom_count=3,
                           total_steps=2, initial_temperature=0.0)
    width = config.escape_half_width
    positions = [(width,width,0.0), (-1.01width,0.0,0.0), (0.0,0.0,1.01width)]
    result = simulate(config; initial_positions=positions, rng=Xoshiro(2))
    @test width ≈ 100e-6
    @test result.escaped == [false,true,true]
    @test length.(result.times) == [2,1,1]
    drifting = initialize_oot(optical_trap=true, beam_intensity=0.0, atom_count=1,
                             total_steps=10, initial_temperature=0.0, gravity=1e4)
    result = simulate(drifting; initial_positions=[(0.99width,0.0,0.0)], rng=Xoshiro(2))
    @test only(result.escaped)
    @test last(only(result.times)) < result.duration
end

@testset "Auxiliary scattering loss" begin
    # Exact Bernoulli survival for a constant hazard, at multiple step sizes.
    b, R, fe, duration = 0.12, 10., 0.30, 0.25
    expected = 1-exp(-b*R*fe*duration)
    @test expected ≈ 0.0860688147
    for n in (250,2500,25000,50000)
        p = OOT.auxiliary_loss_probability(b*R*fe*duration/n)
        @test -expm1(n*log1p(-p)) ≈ expected
    end
    config = initialize_oot(optical_trap=true,optical_pumping=true,
                            auxiliary_scattering_loss=true,atom_count=16,total_steps=400,
                            initial_spread=0,initial_temperature=10e-6)
    line_data = config.auxiliary_loss
    @test length(line_data.bands) == 4
    d2 = filter(b->b.manifold==7,line_data.bands)
    d1 = filter(b->b.manifold==6,line_data.bands)
    @test length(d1) == length(d2) == 2
    @test all(b->OOT.dark_branching(b) ≈ 0.122257052438 && iszero(b.branches[1]),d2)
    @test all(b->b.branches[1] ≈ 1.9352211e6/(1.9352211e6+1.0681415e6+3.1415926535897932e4),d1)
    @test all(b->sum(b.branches) ≈ 1,line_data.bands)
    operator = OOT.auxiliary_scattering_operator(line_data,config.trap.pairs,(0.,0.,0.))
    @test isposdef(operator)
    @test iszero(OOT.auxiliary_scattering_operator(line_data,(),(0.,0.,0.)))
    result = simulate(config;rng=Xoshiro(171))
    @test any(result.lost)
    @test any(>(0),result.excited_dwell)
    @test all(in((OOT.METASTABLE_P2,OOT.METASTABLE_P0)),result.states[result.lost])
    @test !any(result.lost .& result.escaped)
    @test all(last(result.times[i]) == result.loss_times[i] for i in findall(result.lost))
    @test last(OOT.sampled_populations(result).cumulative_loss) == count(result.lost)
end

@testset "Metastable repumping" begin
    origin = (0.,0.,0.)
    beam = RepumpBeam()
    model = OOT.RepumpModel(beam)
    @test sum(model.partial_A) ≈ beam.linewidth
    @test 0 < model.partial_A[2] < beam.linewidth
    for (level,channels) in model.channels
        level.manifold === :D2 || continue
        @test sum(c.rate for c in channels if c.kind === :spontaneous) ≈ beam.linewidth
    end
    @test_throws ArgumentError RepumpBeam(direction=(1,0,0),polarization=(1,0,0))
    @test_throws ArgumentError initialize_oot(metastable_repumping=true)
    config = initialize_oot(optical_trap=true,optical_pumping=true,auxiliary_scattering_loss=true,
                            metastable_repumping=true,atom_count=16,total_steps=400,
                            initial_spread=0,initial_temperature=10e-6)
    result = simulate(config;rng=Xoshiro(171))
    @test sum(length,result.shelving_times) > 0
    @test sum(length,result.repumping_times) > 0
    @test all(>=(0),Iterators.flatten(result.repumping_delays))
    @test sum(length,result.repumping_times) <= sum(length,result.shelving_times)
    @test !any(result.lost)
    @test last(OOT.sampled_populations(result).cumulative_repumping) == sum(length,result.repumping_times)
    clock = OOT.RepumpModel(nothing,OOT.clock_repump_beam())
    @test OOT.repumps(clock,:P0) && !OOT.repumps(clock,:P2) && OOT.repumps(model,:P2)
    for (level,channels) in clock.channels
        level.manifold === :D1 || continue
        @test sum(c.rate for c in channels if c.kind === :spontaneous) ≈ OOT.CLOCK_REPUMP_LINEWIDTH
    end
    @test isapprox(OOT.CLOCK_REPUMP_WAVELENGTH,1388.8e-9;rtol=1e-3)
    @test any(c->c.kind===:absorption,clock.channels[OOT.RepumpLevel(:P0,1,1)])
    @test isempty(clock.channels[OOT.RepumpLevel(:P2,5,5)])
    both = initialize_oot(;geometry=:transverse,auxiliary_photon_scattering=true,
                           metastable_repumping=true,clock_repumping=true)
    @test OOT.repumps(both.repumper,:P0) && OOT.repumps(both.repumper,:P2)
    stuck = OOT.repump_step(origin,origin,OOT.RepumpLevel(:P0,1,1),
        initialize_oot(optical_trap=true,optical_pumping=true,auxiliary_scattering_loss=true,
                       metastable_repumping=true),Xoshiro(3))
    @test stuck[3] == OOT.RepumpLevel(:P0,1,1) && stuck[4] == 0.
    no_light = initialize_oot(optical_trap=true,optical_pumping=true,auxiliary_scattering_loss=true,
                              metastable_repumping=true,repump_beam=RepumpBeam(power=0.))
    level = OOT.RepumpLevel(:P2,5,3)
    @test OOT.repump_step(origin,origin,level,no_light,Xoshiro(5)) == (origin,origin,level,0.)
end

@testset "Threaded transverse loading" begin
    positions = [(i*1e-6,-i*2e-6,i*3e-6) for i in 1:4]
    function check_load(dt)
        config = initialize_oot(;geometry=:transverse,atom_count=4,total_steps=0,time_step=dt)
        result = simulate(config;rng=Random.Xoshiro(42),initial_positions=positions,parallel=true)
        @test first.(result.trajectories) == positions
        return result.momenta
    end
    @test check_load(1e-5) == check_load(5e-6)
end

@testset "Resolved auxiliary scattering and dark drift" begin
    c = initialize_oot(;geometry=:transverse,auxiliary_photon_scattering=true)
    stats = OOT.AuxiliaryPhotonStats()
    level = OOT.RepumpLevel(:P2,5,1)
    velocity = (0.02,-0.01,0.)
    duration = c.time_step/3
    p,m,state,remaining = OOT.auxiliary_dark_step((0.,0.,0.),c.mass.*velocity,
                                                  level,c,Xoshiro(17),stats;duration)
    @test all(isapprox.(p,duration.*velocity))
    @test m == c.mass.*velocity
    @test state == level && remaining==0.
    @test stats.p2_dwell == duration
    @test isnothing(c.repumper)
    R = OOT.auxiliary_scattering_operator(c.auxiliary_loss,c.trap.pairs,(0.,0.,0.))
    @test sqrt(R)'*sqrt(R) ≈ R
end
