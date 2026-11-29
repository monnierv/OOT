module OOT

using Random
using Statistics
using Printf
using CairoMakie

export initialize_oot, simulate, plot_results, LaserParams

const c = 3e8
const h = 6.62607015e-34
const k_B = 1.380649e-23
const epsilon0 = 8.854187817e-12
const mu_B = 9.2740100783e-24
const g_factor = 3/2
const default_mass = 2.88832e-25  # Yb-174 (kg)
const molasses_wavelength = 555.8e-9
const polarizability_wavelength = 1000e-9  # illustrative ground-state transition
const resonance = c / molasses_wavelength
const linewidth = 182e3
const decay_rate = 2π * linewidth
const saturation_intensity = π * h * c * decay_rate / (3 * molasses_wavelength^3)
const recoil_momentum = h / molasses_wavelength

const GROUND = :state1S0
const EXCITED = :state3P1
const RIGHT_CIRCULAR = :right_circular
const LEFT_CIRCULAR = :left_circular

struct LaserParams
    frequency::Float64
    intensity::Float64
    direction::Int
    polarization::Symbol

    function LaserParams(frequency, intensity, direction, polarization)
        direction in (-1, 1) || throw(ArgumentError("beam direction must be +1 or -1"))
        isfinite(frequency) && frequency > 0 && isfinite(intensity) && intensity >= 0 ||
            throw(ArgumentError("invalid beam frequency or intensity"))
        return new(frequency, intensity, direction, polarization)
    end
end

struct OOTConfig
    molasses_lasers::NTuple{2,LaserParams}
    atom_count::Int
    mass::Float64
    initial_temperature::Float64
    initial_spread::Float64
    time_step::Float64
    total_steps::Int
    record_interval::Int
    escape_distance::Float64
    fictitious_sigma::Float64
    fictitious_intensity::Float64
    crossing_half_angle::Float64
    grating_wavevector::Float64
    field_per_intensity::Float64
end

function default_lasers(detuning, intensity)
    frequency = resonance + detuning
    return (LaserParams(frequency, intensity, 1, RIGHT_CIRCULAR),
            LaserParams(frequency, intensity, -1, LEFT_CIRCULAR))
end

"""
    initialize_oot(; kwargs...)

Build a reusable simulation configuration. All inputs are optional. Lengths are
in m, times in s, intensities in W/m², `detuning` in Hz, `mass` in kg,
`initial_temperature` in K, and `crossing_half_angle` in radians.
`initial_spread` is the standard deviation of the initial x positions.
Atoms escape when |x| exceeds `escape_distance`.

Supply `lasers` to override the shared `detuning` and `beam_intensity`.
Provide two counterpropagating molasses beams as
`LaserParams(frequency_hz, intensity, direction, polarization)`, with directions
+1 and -1. The atoms travel along their common axis, so the molasses intensity
is constant along x in this model.

A separate 1000 nm beam pair has a wavevector difference along x and uses
`crossing_half_angle`, `fictitious_intensity`, `fictitious_sigma` (transverse
Gaussian standard deviation), and `vector_polarizability`. The illustrative
ground-state transition is modeled through the fixed polarizability. The
1000 nm beams contribute a light shift only.
"""
function initialize_oot(;
    atom_count::Integer=100,
    mass::Real=default_mass,
    initial_temperature::Real=default_mass * 0.25^2 / (3 * k_B),
    initial_spread::Real=0.002,
    time_step::Real=1e-5,
    total_steps::Integer=100_000,
    record_interval::Integer=10,
    escape_distance::Real=0.01,
    detuning::Real=-500e3,
    beam_intensity::Real=50e-3,
    crossing_half_angle::Real=deg2rad(-0.01),
    fictitious_intensity::Real=50e3,
    fictitious_sigma::Real=0.005,
    vector_polarizability::Real=5e-36,
    lasers=nothing,
)
    atom_count > 0 && total_steps >= 0 && record_interval > 0 ||
        throw(ArgumentError("require atom_count > 0, total_steps ≥ 0, and record_interval > 0"))
    for (name, value) in pairs((; mass, time_step, escape_distance, fictitious_sigma))
        isfinite(value) && value > 0 || throw(ArgumentError("$name must be finite and positive"))
    end
    for (name, value) in pairs((; initial_temperature, initial_spread, fictitious_intensity))
        isfinite(value) && value >= 0 || throw(ArgumentError("$name must be finite and nonnegative"))
    end
    isfinite(crossing_half_angle) && abs(crossing_half_angle) <= π/2 ||
        throw(ArgumentError("crossing_half_angle must be between -π/2 and π/2 radians"))
    isfinite(vector_polarizability) || throw(ArgumentError("vector_polarizability must be finite"))

    beams = if isnothing(lasers)
        default_lasers(detuning, beam_intensity)
    else
        supplied = Tuple(lasers)
        supplied isa NTuple{2,LaserParams} && supplied[1].direction != supplied[2].direction ||
            throw(ArgumentError("lasers must contain two oppositely directed LaserParams"))
        supplied
    end

    q = (4π / polarizability_wavelength) * sin(crossing_half_angle)
    field_per_intensity = vector_polarizability / (g_factor * mu_B * c * epsilon0)
    return OOTConfig(beams, atom_count, mass, initial_temperature, initial_spread,
                     time_step, total_steps, record_interval, escape_distance,
                     fictitious_sigma, fictitious_intensity, crossing_half_angle, q,
                     field_per_intensity)
end

function fictitious_field(position, config)
    # The grating pair is symmetric about an axis transverse to x.
    distance = position * cos(config.crossing_half_angle)
    intensity = config.fictitious_intensity * exp(-distance^2 / (2 * config.fictitious_sigma^2))
    return config.field_per_intensity * intensity * sin(config.grating_wavevector * position)
end

function absorption_rate(velocity, laser, field)
    saturation = laser.intensity / saturation_intensity
    doppler = -resonance / c * velocity * laser.direction
    helicity = laser.polarization === RIGHT_CIRCULAR ? 1 :
               laser.polarization === LEFT_CIRCULAR ? -1 : 0
    zeeman = helicity * g_factor * (mu_B / h) * field
    detuning = laser.frequency - resonance + doppler + zeeman
    return (decay_rate / 2) * saturation / (1 + saturation + (2 * detuning / linewidth)^2)
end

function step(position, momentum, state, config, rng)
    dt = config.time_step
    if state === GROUND
        velocity = momentum / config.mass
        forward, backward = config.molasses_lasers
        total_rate = absorption_rate(velocity, forward, 0.0) +
                     absorption_rate(velocity, backward, 0.0)
        # The field still weights beam choice conditional on absorption.
        if rand(rng) < -expm1(-total_rate * dt)
            field = fictitious_field(position, config)
            forward_rate = absorption_rate(velocity, forward, field)
            backward_rate = absorption_rate(velocity, backward, field)
            selected = rand(rng) * (forward_rate + backward_rate) < forward_rate ?
                forward : backward
            momentum += recoil_momentum * selected.direction
            state = EXCITED
        end
    elseif rand(rng) < -expm1(-decay_rate * dt)
        # The x component of isotropic emission is uniform on [-1, 1].
        momentum += recoil_momentum * (2 * rand(rng) - 1)
        state = GROUND
    end

    return position + (dt / config.mass) * momentum, momentum, state
end

function cloud_summary(positions, momenta, mass)
    speeds = [abs(p) / mass for p in momenta]
    return (median_distance=median(abs.(positions)),
            median_absolute_position=median(abs.(positions)),
            average_speed=mean(speeds),
            kinetic_temperature=mass * mean(abs2, speeds) / k_B)
end

"""
    simulate(config=initialize_oot(); rng=Random.default_rng())

Run a fresh cloud and return histories grouped by atom, final phase-space data,
escape flags, and cloud statistics. Each atom has its own recorded times.
Positions and momenta are scalar x components, in m and kg·m/s. Pass a seeded RNG for reproducible runs.
"""
function simulate(config=initialize_oot(); rng::AbstractRNG=Random.default_rng())
    atoms = 1:config.atom_count
    positions = [config.initial_spread * randn(rng) for _ in atoms]
    momentum_spread = sqrt(config.mass * k_B * config.initial_temperature)
    momenta = [momentum_spread * randn(rng) for _ in atoms]
    states = fill(GROUND, config.atom_count)
    escaped = BitVector([abs(position) > config.escape_distance for position in positions])
    initial = cloud_summary(positions, momenta, config.mass)
    trajectories = [[position] for position in positions]
    momentum_history = [[momentum] for momentum in momenta]
    state_history = [[state] for state in states]
    times = [[0.0] for _ in atoms]

    for i in 1:config.total_steps
        all(escaped) && break
        for j in atoms
            escaped[j] && continue
            positions[j], momenta[j], states[j] = step(positions[j], momenta[j], states[j], config, rng)
            escaped[j] = abs(positions[j]) > config.escape_distance
            if i % config.record_interval == 0 || escaped[j] || i == config.total_steps
                push!(times[j], i * config.time_step)
                push!(trajectories[j], positions[j])
                push!(momentum_history[j], momenta[j])
                push!(state_history[j], states[j])
            end
        end
    end

    final = cloud_summary(positions, momenta, config.mass)
    return (; config, times, trajectories, momentum_history, state_history,
            positions, momenta, states, escaped, initial, final,
            duration=config.total_steps * config.time_step,
            retained_fraction=count(!, escaped) / config.atom_count)
end

"""
    plot_results(result)

Build and return three Makie figures. Call `display` or `save` on the figures
as needed.
"""
function plot_results(result)
    count = result.config.atom_count
    trajectories = Figure()
    ax = Axis(trajectories[1, 1]; title="$count-atom trajectories",
              xlabel="Time (s)", ylabel="x (m)")
    phase_space = Figure()
    phase = Axis(phase_space[1, 1]; title="Phase space", xlabel="x (m)", ylabel="vₓ (m/s)")
    final_positions = Figure()
    final = Axis(final_positions[1, 1]; title="Final positions of $count atoms",
                 xlabel="x (m)", ylabel="Atom index")
    θb = result.config.crossing_half_angle
    angle_label = @sprintf("1000 nm pair  ·  half-angle θb = %.6g mrad  ·  full angle 2θb = %.6g mrad",
                           1e3 * θb, 2e3 * θb)
    for fig in (trajectories, phase_space, final_positions)
        Label(fig[0, 1], angle_label)
    end

    for j in eachindex(result.trajectories)
        points = result.trajectories[j]
        color = result.escaped[j] ? :red : :blue
        times = result.times[j]
        lines!(ax, times, points; linewidth=2)
        scatter!(ax, [first(times)], [first(points)]; color=:green)
        scatter!(ax, [last(times)], [last(points)]; color)
        scatter!(final, [result.positions[j]], [j]; color)
        lines!(phase, points, result.momentum_history[j] ./ result.config.mass)
    end
    hlines!(ax, [0.0]; color=:gray)
    vlines!(final, [0.0]; color=:gray)
    scatter!(phase, [Point2d(0, 0)]; color=:black, markersize=8)
    return (; trajectories, phase_space, final_positions)
end

end # module OOT

if abspath(PROGRAM_FILE) == (@__FILE__)
    result = OOT.simulate()
    foreach(display, values(OOT.plot_results(result)))
    println("Initial cloud = ", result.initial)
    println("Final cloud = ", result.final)
    println("Simulation duration = ", result.duration, " s")
    println("Percent retained = ", 100 * result.retained_fraction, " %")
end
