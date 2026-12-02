if !isdefined(@__MODULE__, :Atom)
    include(joinpath(@__DIR__, "Atom.jl"))
end
if !isdefined(@__MODULE__, :OpticalPhysics)
    include(joinpath(@__DIR__, "OpticalPhysics.jl"))
end
module OOT

using Random
using LinearAlgebra
using Statistics
using CairoMakie

export initialize_oot, simulate, plot_results, LaserParams

using ..Atom
using ..OpticalPhysics

export local_force_coefficients

const default_mass = YB171.mass_kg
const cooling_line = YB171.lines[1]
const cooling_upper = first(s for s in YB171.states if s.manifold_id == 3 && s.two_f == 3)
const resonance = cooling_line.freq / (2π) + cooling_upper.energy
const molasses_wavelength = C0 / resonance
const decay_rate = cooling_line.decay_rate
const cooling_saturation_intensity = saturation_intensity(molasses_wavelength, decay_rate)
const k_B = KB

# Internal state indices. The first two are ground, the next four excited.
const TWO_M = (-1, 1, -3, -1, 1, 3)
const RIGHT_CIRCULAR = :right_circular
const LEFT_CIRCULAR = :left_circular

struct LaserParams
    frequency::Float64
    intensity::Float64
    direction::Int
    polarization::Symbol
    axis::Int

    function LaserParams(frequency, intensity, direction, polarization; axis::Integer=1)
        direction in (-1, 1) || throw(ArgumentError("beam direction must be +1 or -1"))
        isfinite(frequency) && frequency > 0 && isfinite(intensity) && intensity >= 0 ||
            throw(ArgumentError("invalid beam frequency or intensity"))
        polarization in (RIGHT_CIRCULAR, LEFT_CIRCULAR) ||
            throw(ArgumentError("molasses polarization must be :right_circular or :left_circular"))
        axis in 1:3 || throw(ArgumentError("beam axis must be 1 (x), 2 (y), or 3 (z)"))
        return new(frequency, intensity, direction, polarization, axis)
    end
end

struct OOTConfig{N}
    molasses_lasers::NTuple{N,LaserParams}
    atom_count::Int
    mass::Float64
    initial_temperature::Float64
    initial_spread::Float64
    time_step::Float64
    total_steps::Int
    record_interval::Int
    escape_distance::Float64
    gravity::Float64
end

function default_lasers(detuning, intensity)
    frequency = resonance + detuning
    return ntuple(6) do i
        axis = (i + 1) ÷ 2
        forward = isodd(i)
        LaserParams(frequency, intensity, forward ? 1 : -1,
                    forward ? RIGHT_CIRCULAR : LEFT_CIRCULAR; axis)
    end
end

"""
    initialize_oot(; kwargs...)

Build a reusable simulation configuration. All inputs are optional. Lengths are
in m, times in s, intensities in W/m², `detuning` in Hz, `mass` in kg,
and `initial_temperature` in K.
`initial_spread` is the standard deviation of each initial Cartesian coordinate.
Each velocity component is drawn from a Gaussian with standard deviation
0.25 m/s at the default temperature. Atoms escape when their distance from
the origin exceeds `escape_distance`.

By default, 556 nm molasses has a counterpropagating pair along each
Cartesian axis. Supply `lasers` to override the shared `detuning` and
`beam_intensity` with one or more complete pairs of
`LaserParams(frequency_hz, intensity, direction, polarization; axis=1)`.
The beams have uniform intensity. Relative to the fixed x quantization axis,
a transverse circular beam has π weight 1/2 and σ± weights of 1/4 each.

Gravity is an optional acceleration along x in m/s².
"""
function initialize_oot(;
    atom_count::Integer=100,
    mass::Real=default_mass,
    initial_temperature::Real=mass * 0.25^2 / k_B,
    initial_spread::Real=0.002,
    time_step::Real=1e-5,
    total_steps::Integer=100_000,
    record_interval::Integer=10,
    escape_distance::Real=0.01,
    detuning::Real=-500e3,
    beam_intensity::Real=50e-3,
    gravity::Real=0.0,
    lasers=nothing,
)
    atom_count > 0 && total_steps >= 0 && record_interval > 0 ||
        throw(ArgumentError("require atom_count > 0, total_steps ≥ 0, and record_interval > 0"))
    for (name, value) in pairs((; mass, time_step, escape_distance))
        isfinite(value) && value > 0 || throw(ArgumentError("$name must be finite and positive"))
    end
    for (name, value) in pairs((; initial_temperature, initial_spread))
        isfinite(value) && value >= 0 || throw(ArgumentError("$name must be finite and nonnegative"))
    end
    isfinite(gravity) || throw(ArgumentError("gravity must be finite"))

    beams = if isnothing(lasers)
        default_lasers(detuning, beam_intensity)
    else
        supplied = Tuple(lasers)
        !isempty(supplied) && all(laser -> laser isa LaserParams, supplied) ||
            throw(ArgumentError("lasers must contain one or more complete LaserParams pairs"))
        directions = [(laser.axis, laser.direction) for laser in supplied]
        allunique(directions) && all(((axis, sign),) -> (axis, -sign) in directions, directions) ||
            throw(ArgumentError("each supplied axis must have one beam in each direction"))
        supplied
    end

    return OOTConfig{length(beams)}(beams, atom_count, mass, initial_temperature, initial_spread,
                                   time_step, total_steps, record_interval, escape_distance, gravity)
end

# |<1/2 m; 1 q | 3/2 m+q>|². The q labels are in the common x basis.
function line_strength(ground, excited)
    mg, me = TWO_M[ground], TWO_M[excited]
    q = (me - mg) ÷ 2
    abs(q) > 1 && return 0.0
    return q == 0 ? 2/3 : (2 + q * mg) / 3
end

function stimulated_rate(laser, axis_velocity, strength)
    k = 2π * laser.frequency / C0
    delta = 2π * (laser.frequency - resonance) - k * laser.direction * axis_velocity
    saturation = strength * laser.intensity / cooling_saturation_intensity
    return decay_rate * saturation / (2 * (1 + (2delta / decay_rate)^2))
end

function polarization_weight(laser, q)
    if laser.axis == 1
        helicity = laser.polarization === RIGHT_CIRCULAR ? 1 : -1
        return q == helicity ? 1.0 : 0.0
    end
    return iszero(q) ? 0.5 : 0.25
end

# (destination, rate, signed recoil, beam axis, spontaneous emission q).
# Axis zero identifies spontaneous emission.
function cooling_channels(state, velocity, config)
    channels = Tuple{Int,Float64,Float64,Int,Int}[]
    targets = state <= 2 ? (3:6) : (1:2)
    for laser in config.molasses_lasers
        iszero(laser.intensity) && continue
        recoil = HPLANCK * laser.frequency / C0 * laser.direction
        for target in targets
            ground, excited = state <= 2 ? (state, target) : (target, state)
            strength = line_strength(ground, excited)
            iszero(strength) && continue
            q = (TWO_M[excited] - TWO_M[ground]) ÷ 2
            weight = polarization_weight(laser, q)
            iszero(weight) && continue
            rate = stimulated_rate(laser, velocity[laser.axis], strength * weight)
            push!(channels, (target, rate, state <= 2 ? recoil : -recoil, laser.axis, q))
        end
    end
    if state > 2
        for ground in 1:2
            q = (TWO_M[state] - TWO_M[ground]) ÷ 2
            strength = line_strength(ground, state)
            strength > 0 && push!(channels, (ground, decay_rate * strength, 0.0, 0, q))
        end
    end
    return channels
end

function spontaneous_projection(rng, q)
    # Along the quantization axis: π ∝ 1-u², σ ∝ 1+u².
    while true
        u = 2rand(rng) - 1
        weight = q == 0 ? 1 - u^2 : (1 + u^2) / 2
        rand(rng) < weight && return u
    end
end

function emission_direction(rng, projection)
    azimuth_sin, azimuth_cos = sincos(2π * rand(rng))
    transverse = sqrt(1 - projection^2)
    return (projection, transverse * azimuth_cos, transverse * azimuth_sin)
end

function step(position, momentum, state, config, rng)
    remaining = config.time_step
    force = (config.mass * config.gravity, 0.0, 0.0)
    while remaining > 0
        channels = cooling_channels(state, momentum ./ config.mass, config)
        total_rate = sum(channel -> channel[2], channels; init=0.0)
        wait = iszero(total_rate) ? Inf : randexp(rng) / total_rate
        dt = min(wait, remaining)
        position = map((r, p, f) -> r + (p + f * dt / 2) * dt / config.mass, position, momentum, force)
        momentum = map((p, f) -> p + f * dt, momentum, force)
        remaining -= dt
        wait > dt && break
        threshold = rand(rng) * total_rate
        for (target, rate, recoil, axis, q) in channels
            threshold -= rate
            threshold < 0 || continue
            state = target
            if axis != 0
                momentum = Base.setindex(momentum, momentum[axis] + recoil, axis)
            else
                direction = emission_direction(rng, spontaneous_projection(rng, q))
                momentum = map((p, u) -> p - HPLANCK / molasses_wavelength * u, momentum, direction)
            end
            break
        end
    end
    return position, momentum, state
end

# Local stationary populations with a uniform, unpolarized initial ground mixture.
# Conserved left modes fix the populations of disconnected pumping classes.
function local_mean_force(velocity::NTuple{3,Real}, config)
    generator = zeros(6, 6)
    scattering = zeros(3, 6)
    for state in 1:6
        for (target, rate, recoil, axis, _) in cooling_channels(state, velocity, config)
            generator[target, state] += rate
            generator[state, state] -= rate
            axis != 0 && (scattering[axis, state] += rate * recoil)
        end
    end
    populations = [0.5, 0.5, 0.0, 0.0, 0.0, 0.0]
    # Project onto stationary classes using left/right null spaces.
    scale = maximum(abs, generator)
    if scale > 0
        right = nullspace(generator / scale)
        left = nullspace(transpose(generator / scale))
        populations = right * ((left' * right) \ (left' * populations))
    end
    force = scattering * populations
    force[1] += config.mass * config.gravity
    return Tuple(force)
end

"""Return the stationary force (N) and diagonal damping coefficients (kg/s) at rest."""
function local_force_coefficients(config; dv=1e-4)
    isfinite(dv) && dv > 0 || throw(ArgumentError("dv must be finite and positive"))
    force = local_mean_force((0.0, 0.0, 0.0), config)
    beta = ntuple(3) do axis
        velocity = ntuple(i -> i == axis ? dv : 0.0, 3)
        -(local_mean_force(velocity, config)[axis] -
          local_mean_force(map(-, velocity), config)[axis]) / (2dv)
    end
    return (; force, beta)
end

function cloud_summary(positions, momenta, mass)
    speeds = [norm(p) / mass for p in momenta]
    temperature_xyz = ntuple(3) do axis
        velocities = [p[axis] / mass for p in momenta]
        mass * var(velocities; corrected=false) / k_B
    end
    return (median_distance=median(norm.(positions)),
            median_absolute_position=median(abs(p[1]) for p in positions),
            average_speed=mean(speeds),
            rms_speed=sqrt(mean(abs2, speeds)),
            temperature_xyz=temperature_xyz,
            kinetic_temperature=mean(temperature_xyz))
end

"""
    simulate(config=initialize_oot(); rng=Random.default_rng())

Run a fresh cloud and return histories grouped by atom, final phase-space data,
escape flags, and cloud statistics. Each atom has its own recorded times.
Positions and momenta are (x, y, z) tuples, in m and kg·m/s.
The three-dimensional kinetic temperature is the mean of the three axis temperatures. Internal
states are indices into `OOT.F_LEVEL` and `OOT.TWO_M` (twice mF). Pass a seeded RNG for reproducible runs.
"""
function simulate(config=initialize_oot(); rng::AbstractRNG=Random.default_rng())
    atoms = 1:config.atom_count
    positions = [ntuple(_ -> config.initial_spread * randn(rng), 3) for _ in atoms]
    momentum_spread = sqrt(config.mass * k_B * config.initial_temperature)
    momenta = [ntuple(_ -> momentum_spread * randn(rng), 3) for _ in atoms]
    states = rand(rng, 1:2, config.atom_count)
    escaped = BitVector([norm(position) > config.escape_distance for position in positions])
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
            escaped[j] = norm(positions[j]) > config.escape_distance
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

"""Build Makie plots of position, velocity, and final positions projected onto x."""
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
    trajectories_x = [first.(trajectory) for trajectory in result.trajectories]
    for j in eachindex(trajectories_x)
        points = trajectories_x[j]
        color = result.escaped[j] ? :red : :blue
        times = result.times[j]
        lines!(ax, times, points; linewidth=2)
        scatter!(ax, [first(times)], [first(points)]; color=:green)
        scatter!(ax, [last(times)], [last(points)]; color)
        scatter!(final, [result.positions[j][1]], [j]; color)
        lines!(phase, points, first.(result.momentum_history[j]) ./ result.config.mass)
    end
    hlines!(ax, [0.0]; color=:gray)
    vlines!(final, [0.0]; color=:gray)
    hlines!(phase, [0.0]; color=:gray, linestyle=:dash)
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
