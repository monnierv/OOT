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
    for state in 3:6
        @test sum(OOT.line_strength(g, state) for g in 1:2) ≈ 1
    end
    @test [OOT.polarization_weight(config.molasses_lasers[3], q) for q in -1:1] ==
          [0.25, 0.5, 0.25]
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

    recoil = initialize_oot(beam_intensity=0, time_step=1e-3)
    _, momentum, state = OOT.step((0.0, 0.0, 0.0), (0.0, 0.0, 0.0), 3, recoil, Xoshiro(8))
    @test state <= 2
    @test all(!iszero, momentum)
    @test norm(momentum) ≈ HPLANCK / OOT.molasses_wavelength
end
