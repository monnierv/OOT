using Test
using LinearAlgebra
using Random

include("OOT.jl")
using .OOT
using .OpticalPhysics

@testset "Ytterbium molasses transitions" begin
    config = initialize_oot()
    @test OOT.resonance ≈ 539390405761e3 rtol=2e-15
    @test Set((laser.axis, laser.direction) for laser in config.molasses_lasers) ==
          Set((axis, sign) for axis in 1:3 for sign in (-1, 1))
    @test length(initialize_oot(lasers=config.molasses_lasers[1:2]).molasses_lasers) == 2
    @test_throws ArgumentError initialize_oot(lasers=config.molasses_lasers[1:3])
    @test all(laser -> laser.intensity == OOT.cooling_saturation_intensity, config.molasses_lasers)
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
    config = initialize_oot(detuning=0.0)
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
