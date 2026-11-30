include(joinpath(@__DIR__, "OOTExperiments.jl"))

using CairoMakie
using LinearAlgebra
using Statistics

const ZERO_VECTOR = (0.0, 0.0, 0.0)
const VECTOR_MAGNITUDE = 1.649e-36
const CASES = (
    ("Ground only", 1, 0),
    ("Excited only", 0, 1),
    ("Same sign", 1, 1),
    ("Opposite sign", 1, -1),
)

function comparison_config(reference, ground, excited)
    return initialize_oot(; reference.atom_count, reference.mass, reference.initial_temperature,
        reference.initial_spread, reference.time_step, reference.total_steps, reference.record_interval,
        reference.escape_distance, reference.fictitious_sigma, reference.fictitious_intensity,
        reference.transverse_fictitious_intensity,
        reference.crossing_half_angle, reference.gravity, reference.auxiliary_peak_scattering,
        lasers=reference.molasses_lasers,
        vector_polarizability=ground * VECTOR_MAGNITUDE, excited_vector=excited * VECTOR_MAGNITUDE,
        ground_scalar=0, excited_scalar=0, excited_tensor=0)
end

axis_vector(axis, value) = ntuple(i -> i == axis ? value : 0.0, 3)
net_force(config, position, velocity=ZERO_VECTOR) = OOT.local_mean_force(position, velocity, config)

function jacobian(f, point, step)
    return hcat([collect(f(point .+ axis_vector(axis, step)) .-
                         f(point .- axis_vector(axis, step))) ./ (2step) for axis in 1:3]...)
end

function local_response(config, position, spacing; dx=spacing / 2000, dv=5e-5)
    stiffness = -jacobian(r -> net_force(config, r), position, dx)
    damping = -jacobian(v -> net_force(config, position, v), ZERO_VECTOR, dv)
    generator = [zeros(3, 3) Matrix{Float64}(I, 3, 3);
                 -stiffness/config.mass -damping/config.mass]
    return (; stiffness, damping, max_growth=maximum(real, eigvals(generator)))
end

function nearest_stable(config, spacing)
    force(r) = net_force(config, r)
    candidates = NTuple{3,Float64}[]
    for seed in Iterators.product((-0.45, -0.25, 0.0, 0.25, 0.45),
                                  (-0.45, -0.25, 0.0, 0.25, 0.45),
                                  (-0.45, -0.25, 0.0, 0.25, 0.45))
        r = seed .* spacing
        for _ in 1:28
            f = force(r)
            if norm(f) < 1e-36
                response = local_response(config, r, spacing)
                if response.max_growth < 0
                    refined = local_response(config, r, spacing; dx=spacing / 4000)
                    # Near-neutral modes can appear stable at a finite grid
                    # step. Require the slowest rate to survive refinement.
                    if refined.max_growth < 0 &&
                       isapprox(refined.max_growth, response.max_growth; rtol=0.2)
                        push!(candidates, r)
                    end
                end
                break
            end
            update = try
                jacobian(force, r, spacing / 2000) \ collect(f)
            catch err
                err isa SingularException || rethrow()
                break
            end
            r = r .- Tuple(update .* min(1.0, (spacing / 8) / norm(update)))
            maximum(abs, r) > spacing && break
        end
    end
    isempty(candidates) && return nothing
    r = argmin(norm, candidates)
    return (; position=r, local_response(config, r, spacing)...)
end

function transition_shifts(config, axis, position)
    profile = OOT.auxiliary_profile(position, config)
    energies = ntuple(state -> first(OOT.potential_and_force(state, profile, config)), 6)
    shifts = Dict{Tuple{Int,Int},Vector{Float64}}()
    for beam in config.molasses_lasers
        beam.axis == axis || continue
        for g in 1:2, e in 3:6
            q = (OOT.TWO_M[e] - OOT.TWO_M[g]) ÷ 2
            OOT.line_strength(g, e) > 0 && OOT.polarization_weight(beam, q) > 0 || continue
            push!(get!(() -> Float64[], shifts, (beam.direction, g)),
                  OOT.transition_energy(config, energies[g], energies[e]) / OOT.HPLANCK)
        end
    end
    return shifts
end

function localization(result, spacing)
    # Measure positional spread on the scale of a lattice cell, independent
    # of the internal state or the location of a particular well.
    spans = Float64[]
    for j in eachindex(result.trajectories)
        result.escaped[j] && continue
        first_index = searchsortedfirst(result.times[j], result.duration - 0.1)
        tail = view(result.trajectories[j], first_index:length(result.trajectories[j]))
        push!(spans, maximum(axis -> maximum(p -> p[axis], tail) -
                                     minimum(p -> p[axis], tail), 1:3))
    end
    return (; narrow=count(<(spacing/2), spans),
            median_max_span=isempty(spans) ? NaN : median(spans))
end

function probe(reference, case; seed=42)
    name, ground, excited = case
    config = comparison_config(reference, ground, excited)
    spacing = 2π / abs(config.grating_wavevector)
    result = simulate(config; rng=Xoshiro(seed))
    origin = local_response(config, ZERO_VECTOR, spacing)
    stable = nearest_stable(config, spacing)
    axial_shifts = transition_shifts(config, 1, axis_vector(1, spacing / 4))
    transverse_shifts = transition_shifts(config, 2, axis_vector(2, spacing / 4))
    site = localization(result, spacing)
    return (; name, config, spacing, result, origin, stable, axial_shifts, transverse_shifts, site)
end

function plot_force_components(cases, component)
    fig = Figure(size=(1180, 460))
    label = component === :scattering ? "Stationary scattering force Fₓ at v = 0" :
                                        "Stationary conservative force along each cut"
    Label(fig[0, 1:3], label)
    for axis in 1:3
        ax = Axis(fig[1, axis]; xlabel="$(("x", "y", "z")[axis]) (μm)",
                  ylabel="Force (10⁻²⁷ N)", title="Cut along $(("x", "y", "z")[axis])")
        for case in cases
            points = range(-case.spacing/2, case.spacing/2; length=241)
            # The transverse molasses pairs have equal rates at v=0, so
            # scattering along y and z cancels. Show Fx on all three cuts.
            force_axis = component === :scattering ? 1 : axis
            forces = [getproperty(OOT.stationary_force_components(axis_vector(axis, x),
                          ZERO_VECTOR, case.config), component)[force_axis] for x in points]
            lines!(ax, 1e6 .* points, 1e27 .* forces; label=case.name)
        end
        axis == 3 && axislegend(ax)
    end
    return fig
end

function compare_vector_shifts(; output_dir=@__DIR__, seed=42)
    reference = oot_configurations().wider_angle
    jobs = map(case -> Threads.@spawn(probe(reference, case; seed)), CASES)
    cases = map(fetch, jobs)
    initial_cloud(result) = map(history -> first.(history),
                                (result.trajectories, result.momentum_history, result.state_history))
    @assert all(case -> initial_cloud(case.result) == initial_cloud(first(cases).result), cases)
    for case in cases
        println(case.name)
        @show 1e6 .* case.result.final.temperature_xyz case.result.retained_fraction case.site
        @show case.axial_shifts case.transverse_shifts diag(case.origin.stiffness) diag(case.origin.damping)
        @show case.stable
        for axis in 1:3
            r = axis_vector(axis, case.spacing / 8)
            @show axis OOT.stationary_force_components(r, ZERO_VECTOR, case.config)
        end
    end
    for component in (:scattering, :conservative)
        save(joinpath(output_dir, "oot_vector_shift_$component.png"),
             plot_force_components(cases, component))
    end
    return cases
end

if abspath(PROGRAM_FILE) == (@__FILE__)
    compare_vector_shifts()
end
