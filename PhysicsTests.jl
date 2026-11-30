using Test
using LinearAlgebra
using Random
using WignerSymbols

include("OOT.jl")
using .OOT, .Atom, .Polarizability, .OpticalPhysics

@testset "Hyperfine data and E1 normalization" begin
    for (manifold, expected) in ((1, [1]), (2, [1]), (3, [1, 3]), (4, [3, 5]))
        @test sort(unique(s.two_f for s in YB171.states if s.manifold_id == manifold)) == expected
    end
    @test OOT.resonance ≈ 539390405761e3 rtol=2e-15
    ground = first(YB171.states)
    @test hyperfine_lande(YB171, ground) ≈ -0.49367 * MU_N / (0.5 * MU_B)
    line = YB171.lines[1]
    d = reduced_dipole_fine(YB171, line)
    @test d^2 * line.freq^3 / (9π * EPS0 * HBAR * C0^3) ≈ line.decay_rate
    @test sum(abs2(reduced_dipole_hyperfine(YB171, line, 1/2, Fp)) for Fp in (1/2, 3/2)) ≈ 2d^2
    @test all(iszero(reduced_dipole_fine(YB171, l)) for l in YB171.lines[12:13])
    @test all(t.line_id ∉ (12, 13) for t in YB171.transitions)
    @test vector_polarizability(YB171, ground, 0.0) == 0
    @test !iszero(vector_polarizability(YB171, ground, 1e15))
    @test tensor_polarizability(YB171, ground, 1e15) == 0
    @test isnan(scalar_polarizability(YB171, ground, 2π * OOT.resonance))
    for upper in unique(l.to_manifold for l in YB171.lines)
        @test sum(l.branching_ratio for l in YB171.lines if l.to_manifold == upper) ≈ 1
    end
    for line in YB171.lines
        @test line.freq ≈ 2π * (Atom._YB171_CENTERS_HZ[line.to_manifold] -
                                Atom._YB171_CENTERS_HZ[line.from_manifold])
    end
end

@testset "Stark, Zeeman, and polarization conventions" begin
    linear = [1.0, 0.0, 0.0]
    circular = [1.0, -im, 0.0] / sqrt(2)
    @test optical_spin(linear) == zeros(3)
    @test optical_spin(circular) ≈ [0, 0, 1]
    @test optical_spin(conj.(circular)) ≈ -optical_spin(circular)
    as, av, at, intensity = 1e-39, 2e-39, 3e-39, 1e4
    F, m, g = 1/2, 1/2, -0.0005
    U(spin; I=intensity) = stark_energy(as, av, at, I, F, m, spin, 0.0)
    @test U(0) ≈ -as * intensity / (2C0 * EPS0)
    @test U(1) + U(-1) ≈ 2U(0)
    @test U(1; I=2intensity) ≈ 2U(1)
    field = fictitious_field(av, intensity, F, g, 1.0)
    @test U(1) - U(0) ≈ g * MU_B * m * field atol=1e-48
    @test fictitious_field(av, 2intensity, F, g, -1.0) ≈ -2field
    @test fictitious_field(av, intensity, F, 0.0, 1.0) === nothing
    @test tesla_to_gauss(1e-4) == 1
    @test gradient_to_gauss_per_cm(1e-2) == 1
    @test coherent_observables([linear, -linear]).intensity == 0
    @test coherent_observables([linear, linear]).intensity == 4

    ground = first(YB171.states)
    beams = [GaussianBeam(1, 1e-3, 1000e-9, zeros(3), [0, 0, 1], e)
             for e in (circular, conj.(circular))]
    @test norm(beam_fictitious_field(YB171, ground, beams, zeros(3))) < 1e-20
    alpha = scalar_polarizability(YB171, ground, 2π*C0/1e-6)
    @test beam_stark_energy(YB171, ground, beams, zeros(3), [0, 0, 1]) ≈
          -alpha * gaussian_peak(1, 1e-3) / (C0 * EPS0)

    # Tune-out between the Rb D lines in the tabulated model.
    gstate = first(RB87.states)
    a, b = RB87.lines[1].freq + 2π*1e11, RB87.lines[2].freq - 2π*1e11
    scalar(w) = scalar_polarizability(RB87, gstate, w)
    @test scalar(a) < 0 < scalar(b)
    for _ in 1:55
        mid = (a + b) / 2
        if scalar(mid) < 0
            a = mid
        else
            b = mid
        end
    end
    tuneout = (a + b) / 2
    @test abs(scalar(tuneout)) < 1e-49
    @test abs(vector_polarizability(RB87, gstate, tuneout)) > 1e-42
    @test scattering_rate(tuneout - RB87.lines[1].freq, RB87.lines[1].decay_rate, 0.1) > 0

    # Independent m-resolved check with the rotating and counter-rotating
    # matrix elements evaluated separately, including downward transitions.
    state = first(s for s in YB171.states if s.manifold_id == 4 && s.two_f == 5 && s.two_mf == 1)
    F, m = f_value(state), mf_value(state)
    omega = 2π * C0 / 1500e-9
    as, av, at = Polarizability.polarizabilities(YB171, state, omega)
    strength(Fp, q, reduced) = abs(m+q) <= Fp ?
        abs2(reduced * Float64(wigner3j(Fp, 1, F, -m-q, q, m))) : 0.0
    for q in -1:1
        direct = 0.0
        for line in YB171.lines
            up = line.from_manifold == state.manifold_id
            (up || line.to_manifold == state.manifold_id) || continue
            other = up ? line.to_manifold : line.from_manifold
            for (Fp, energy) in Polarizability._excited_flevels(YB171, other)
                reduced = up ? reduced_dipole_hyperfine(YB171, line, F, Fp) :
                               reduced_dipole_hyperfine(YB171, line, Fp, F)
                iszero(reduced) && continue
                transition = (up ? line.freq : -line.freq) + 2π * (energy - state.energy)
                direct += strength(Fp, q, reduced) / (transition - omega) +
                          strength(Fp, -q, reduced) / (transition + omega)
            end
        end
        @test stark_energy(as, av, at, intensity, F, m, -q, q == 0) ≈
              -intensity * direct / (2C0 * EPS0 * HBAR)
    end
end

@testset "Gaussian gradients" begin
    w = 1e-3
    make(center) = GaussianBeam(1, w, 1e-6, center, [0, 0, 1], [1, 0, 0])
    beam = make(zeros(3))
    @test last(gaussian_intensity_gradient(beam, zeros(3))) == zeros(3)
    @test last(gaussian_intensity_gradient(beam, [w/2, 0, 0]))[1] ≈
          -2gaussian_peak(1, w) / (sqrt(exp(1)) * w)
    offset = [w/3, w/4, 1.0]
    _, gradient = gaussian_intensity_gradient(beam, offset)
    for axis in 1:3
        dx = [i == axis ? 1e-8 : 0.0 for i in 1:3]
        numerical = (first(gaussian_intensity_gradient(beam, offset + dx)) -
                     first(gaussian_intensity_gradient(beam, offset - dx))) / 2e-8
        @test gradient[axis] ≈ numerical rtol=1e-6
    end
    _, plus = gaussian_intensity_gradient(make([w/2, 0, 0]), zeros(3))
    _, minus = gaussian_intensity_gradient(make([-w/2, 0, 0]), zeros(3))
    @test plus + minus == zeros(3)
    @test fictitious_field(2e-39, plus[1] - minus[1], 0.5, 1.0, 1.0) != 0
end

@testset "OOT motion and rates" begin
    cfg = initialize_oot(crossing_half_angle=0.01, ground_scalar=2e-36,
                        excited_scalar=1e-36, excited_vector=1e-36, excited_tensor=1e-36)
    @test cfg.grating_wavevector ≈ 4π*sin(0.01)/1e-6
    for state in 1:6
        x, dx = 8e-6, 1e-9
        energy(x) = OOT.potential_and_force(state, OOT.auxiliary_profile(x, cfg), cfg)[1]
        force = OOT.potential_and_force(state, OOT.auxiliary_profile(x, cfg), cfg)[2][1]
        @test force ≈ -(energy(x+dx) - energy(x-dx)) / (2dx) rtol=1e-6
        @test conservative_potential(x, 0.0, state, cfg) ≈ energy(x)
    end
    for state in 3:6
        @test sum(OOT.line_strength(g, state) for g in 1:2) ≈ 1
    end
    uniform = initialize_oot(atom_count=1, beam_intensity=0, crossing_half_angle=π/2,
                             fictitious_intensity=0, gravity=-9.81,
                             initial_spread=0, initial_temperature=0, total_steps=10)
    @test isapprox(local_force_coefficients(uniform).kappa, 0.0; atol=1e-50)
    result = simulate(uniform; rng=Xoshiro(42))
    @test first(only(result.positions)) ≈ uniform.gravity * result.duration^2 / 2
    @test first(only(result.momenta)) ≈ uniform.mass * uniform.gravity * result.duration
    @test only(result.positions)[2:3] == (0.0, 0.0)
    @test only(result.momenta)[2:3] == (0.0, 0.0)
    default = local_force_coefficients(initialize_oot())
    @test default.beta > 0
    @test isfinite(default.kappa)
    @test isfinite(local_force_coefficients(cfg).force)
    @test initialize_oot(tabulated_auxiliary=true).polarizabilities[1][1] > 0
end

@testset "Finite auxiliary beam overlap" begin
    cfg = initialize_oot(crossing_half_angle=0.3, fictitious_sigma=10e-6)
    waist = 2 * cfg.fictitious_sigma
    power = cfg.fictitious_intensity * π * waist^2 / 4
    s, c = sincos(cfg.crossing_half_angle)
    x, y = 20e-6, 3e-6
    profile = OOT.auxiliary_profile(x, y, cfg, cfg.crossing_half_angle, cfg.grating_wavevector)
    beams = [GaussianBeam(power, waist, OOT.polarizability_wavelength, zeros(3),
                          direction, ntuple(i -> Float64(i == transverse), 3))
             for (pair, (_, transverse, _)) in enumerate(OOT.AUXILIARY_FRAMES)
             for direction in profile.beam_directions[2pair-1:2pair]]
    samples = [gaussian_intensity_gradient(beam, [x, y, 0.0]) for beam in beams]
    @test profile.intensity ≈ sum(first, samples)
    @test collect(profile.gradient) ≈ sum(last, samples)
    @test OOT.auxiliary_profile(0.0, cfg).envelope == 3.0
    @test OOT.auxiliary_profile(10 * cfg.fictitious_sigma, cfg).axial_overlap < 1e-8
    half_turn = initialize_oot(crossing_half_angle=π/2, fictitious_sigma=10e-6)
    rayleigh = π * waist^2 / OOT.polarizability_wavelength
    @test OOT.auxiliary_profile(rayleigh, half_turn).axial_overlap ≈ 0.5

    cfg = initialize_oot(crossing_half_angle=0.01)
    limit = OOT.overlap_extent(cfg, 1.0, 0.01)
    @test limit ≈ sqrt(2log(100)) * cfg.fictitious_sigma / cos(cfg.crossing_half_angle)
    wells = OOT.potential_minima(cfg, 2, -1.0, 1.0; minimum_overlap=0.01)
    @test !isempty(wells) && maximum(abs, wells) <= limit
end

@testset "Six beams per wavelength" begin
    config = initialize_oot(crossing_half_angle=0.01)
    @test Set((laser.axis, laser.direction) for laser in config.molasses_lasers) ==
          Set((axis, sign) for axis in 1:3 for sign in (-1, 1))
    @test length(initialize_oot(lasers=config.molasses_lasers[1:2]).molasses_lasers) == 2
    @test_throws ArgumentError initialize_oot(lasers=config.molasses_lasers[1:3])
    @test [OOT.polarization_weight(config.molasses_lasers[3], q) for q in -1:1] ==
          [0.25, 0.5, 0.25]
    origin = (0.0, 0.0, 0.0)
    profile = OOT.auxiliary_profile(origin, config)
    @test length(profile.beam_directions) == 6
    @test profile.intensity == 3 * config.fictitious_intensity
    for axis in 1:3
        direction_difference = profile.beam_directions[2axis-1] .- profile.beam_directions[2axis]
        @test direction_difference == ntuple(i -> i == axis ? 2sin(config.crossing_half_angle) : 0.0, 3)
        probe = ntuple(i -> i == axis ? 0.01 : 0.0, 3)
        @test OOT.local_mean_force(origin, probe, config)[axis] <
              OOT.local_mean_force(origin, map(-, probe), config)[axis]
        @test !iszero(profile.spin_gradient[axis])
    end
end

@testset "Ground-referenced common fictitious field" begin
    alpha = 1.649e-36
    config = initialize_oot(crossing_half_angle=0.01, vector_polarizability=alpha,
                            ground_referenced_field=true)
    @test config.polarizabilities[1][2] == alpha
    profile = OOT.auxiliary_profile((12.5e-6, 0.0, 0.0), config)
    field = fictitious_field(alpha, 1.0, 0.5, -0.000536, profile.spin_intensity)
    energies = ntuple(i -> first(OOT.potential_and_force(i, profile, config)), 6)
    for state in 1:6
        g = state <= 2 ? -0.000536 : 0.995
        @test energies[state] ≈ g * MU_B * (OOT.TWO_M[state] / 2) * field
    end
    @test energies[4] / energies[1] ≈ 0.995 / -0.000536
    @test OOT.transition_energy(config, energies[1], energies[4]) == energies[4]
    @test OOT.transition_energy(initialize_oot(), energies[1], energies[4]) ==
          energies[4] - energies[1]
end

@testset "Axial restoration with weaker transverse gratings" begin
    config = initialize_oot(crossing_half_angle=0.01, vector_polarizability=1.649e-36,
                            ground_referenced_field=true, transverse_fictitious_intensity=0.5)
    period = 2π / abs(config.grating_wavevector)
    r = (period/8, period/4, period/4)
    h = period/100_000
    lo, hi = (r[1] - h, r[2], r[3]), (r[1] + h, r[2], r[3])
    for state in 3:6
        analytic = last(OOT.potential_and_force(state, OOT.auxiliary_profile(r, config), config))[1]
        numerical = -(conservative_potential(hi..., state, config) -
                      conservative_potential(lo..., state, config)) / (2h)
        @test analytic ≈ numerical rtol=1e-6
    end
    for x in (-period/16, period/16), y in (-period/4, period/4), z in (-period/4, period/4)
        @test x * OOT.local_mean_force((x, y, z), (0.0, 0.0, 0.0), config)[1] < 0
    end
end

@testset "Three-dimensional OOT motion" begin
    config = initialize_oot(crossing_half_angle=0.3, fictitious_sigma=20e-6,
                            excited_scalar=1e-36, excited_vector=1e-36, excited_tensor=1e-36)
    position = (8e-6, 12e-6, 16e-6)
    dx = 1e-10
    for state in (1, 3)
        profile = OOT.auxiliary_profile(position, config)
        _, force = OOT.potential_and_force(state, profile, config)
        for axis in 1:3
            lo = ntuple(j -> position[j] - (j == axis ? dx : 0.0), 3)
            hi = ntuple(j -> position[j] + (j == axis ? dx : 0.0), 3)
            gradient = (conservative_potential(hi..., state, config) -
                        conservative_potential(lo..., state, config)) / (2dx)
            @test force[axis] ≈ -gradient rtol=1e-6
        end
        @test all(!iszero, force)
    end
    free = initialize_oot(atom_count=2, beam_intensity=0, fictitious_intensity=0, total_steps=10)
    result = simulate(free; rng=Xoshiro(5))
    for j in eachindex(result.positions)
        initial = first(result.trajectories[j])
        momentum = first(result.momentum_history[j])
        @test result.momenta[j] == momentum
        @test collect(result.positions[j]) ≈ collect(initial .+ momentum .* (result.duration / free.mass))
        @test result.positions[j][2:3] != initial[2:3]
    end
    @test result.final.temperature_xyz == result.initial.temperature_xyz
    emission = OOT.emission_direction(Xoshiro(8), 0.3)
    @test emission[1] == 0.3 && norm(emission) ≈ 1
    recoil_only = initialize_oot(beam_intensity=0, fictitious_intensity=0, time_step=1e-3)
    _, momentum, state = OOT.step((0.0, 0.0, 0.0), (0.0, 0.0, 0.0), 3, recoil_only, Xoshiro(8))
    @test state <= 2
    @test all(!iszero, momentum)
    @test norm(momentum) ≈ OOT.HPLANCK / OOT.molasses_wavelength
end
