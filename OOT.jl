if !isdefined(@__MODULE__, :Atom)
    include(joinpath(@__DIR__, "Atom.jl"))
end
if !isdefined(@__MODULE__, :OpticalPhysics)
    include(joinpath(@__DIR__, "OpticalPhysics.jl"))
end
if !isdefined(@__MODULE__, :OOTPhysics)
    include(joinpath(@__DIR__, "OOTPhysics.jl"))
end
module OOT

using Random
using LinearAlgebra
using Statistics
using Printf
using CairoMakie

export initialize_oot, simulate, plot_trajectories, plot_trajectories_3d, plot_results, LaserParams

using ..Atom
using ..OpticalPhysics
import ..OOTPhysics

export local_force_coefficients

const default_mass = YB171.mass_kg
const cooling_line = YB171.lines[1]
const cooling_upper = first(s for s in YB171.states if s.manifold_id == 3 && s.two_f == 3)
const resonance = cooling_line.freq / (2π) + cooling_upper.energy
const molasses_wavelength = C0 / resonance
const decay_rate = cooling_line.decay_rate
const cooling_saturation_intensity = saturation_intensity(molasses_wavelength, decay_rate)
const k_B = KB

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

struct OpticalTrap{P,C}
    pairs::P
    excited::OOTPhysics.Manifold
    conservative_manifold::C
    tensor_polarizability::Float64
end

struct OOTConfig{N,T}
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
    trap::T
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
The beams have uniform intensity, defaulting to one saturation intensity per beam.
Scattering uses detuning-weighted cross-saturation with no resolved magnetic sublevels.

Gravity is an optional acceleration along x in m/s².

The 556 nm beams use the same effective scattering model as the visualizer.
Set `optical_trap=true` to add the mirrored 1000 nm geometry and its projected
excited-state Zeeman shifts to the Doppler detunings. The scattering detuning
uses an effective unit magnetic projection per helicity.
Set `auxiliary_pairs` to override the geometry or `excited_manifold` to
override its coupling. The mirrored geometry has a zero-field crossing at
the origin. Set `conservative_force=:ground` or `:excited` to apply the full
3D vector Stark gradient for that fixed manifold and its selected mF.
The default is `:off`. The fixed-manifold force is independent of the
scattering cycle, which does not resolve internal-state populations.
Set `tensor_polarizability` (SI) to include a flat excited-state tensor response
in scattering. The F=3/2 eigenstates redistribute each beam's stretched-state
oscillator strength. The projected vector detuning convention is retained.
Tensor spectra update once per time step. Doppler shifts update at each event.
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
    detuning::Real=-120e3,
    beam_intensity::Real=cooling_saturation_intensity,
    gravity::Real=0.0,
    lasers=nothing,
    optical_trap::Bool=false,
    auxiliary_pairs=nothing,
    excited_manifold::OOTPhysics.Manifold=OOTPhysics.DEFAULT_EXCITED,
    conservative_force::Symbol=:off,
    tensor_polarizability::Real=0.0,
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

    conservative_force in (:off, :ground, :excited) ||
        throw(ArgumentError("conservative_force must be :off, :ground, or :excited"))
    optical_trap || conservative_force === :off ||
        throw(ArgumentError("conservative_force requires optical_trap=true"))
    isfinite(Float64(tensor_polarizability)) ||
        throw(ArgumentError("tensor_polarizability must be finite"))
    if !iszero(tensor_polarizability) && (!optical_trap || excited_manifold.F != 1.5)
        throw(ArgumentError("tensor scattering requires optical_trap=true and excited F=3/2"))
    end
    trap = if optical_trap
        trap_pairs = isnothing(auxiliary_pairs) ? OOTPhysics.mirrored_pairs() : Tuple(auxiliary_pairs)
        manifold = conservative_force === :ground ? OOTPhysics.DEFAULT_GROUND :
                   conservative_force === :excited ? excited_manifold : nothing
        OpticalTrap(trap_pairs, excited_manifold, manifold, Float64(tensor_polarizability))
    else
        isnothing(auxiliary_pairs) || throw(ArgumentError("auxiliary_pairs requires optical_trap=true"))
        nothing
    end
    return OOTConfig(beams, Int(atom_count), Float64(mass), Float64(initial_temperature),
                     Float64(initial_spread), Float64(time_step), Int(total_steps),
                     Int(record_interval), Float64(escape_distance), Float64(gravity), trap)
end

function emission_direction(rng, projection)
    azimuth_sin, azimuth_cos = sincos(2π * rand(rng))
    transverse = sqrt(1 - projection^2)
    return (projection, transverse * azimuth_cos, transverse * azimuth_sin)
end

trap_field(position, ::Nothing) = (0.0, 0.0, 0.0)

function trap_field(position, trap)
    point = OOTPhysics.evaluate(trap.pairs, OOTPhysics.DEFAULT_GROUND, trap.excited, position...)
    return point.excited.field
end

has_conservative_force(::Nothing) = false
has_conservative_force(trap::OpticalTrap) = !isnothing(trap.conservative_manifold) &&
                                         !iszero(trap.conservative_manifold.alpha_v)

function vector_stark_force(position, trap)
    state = trap.conservative_manifold
    sample = OOTPhysics.evaluate(trap.pairs, OOTPhysics.DEFAULT_GROUND, state, position...)
    return sample.excited.force_xyz
end

zeeman_projection(field, ::Nothing, axis) = 0.0
zeeman_projection(field, trap, axis) = trap.excited.gF * OOTPhysics.MU_B / OOTPhysics.HBAR * field[axis]

function trap_saturation(laser, velocity, field, trap)
    k = 2π * laser.frequency / C0
    helicity = laser.polarization === RIGHT_CIRCULAR ? 1 : -1
    projection = zeeman_projection(field, trap, laser.axis)
    delta = 2π * (laser.frequency - resonance) -
            k * laser.direction * velocity[laser.axis] - helicity * projection
    return OOTPhysics.detuned_saturation(delta, laser.intensity / cooling_saturation_intensity, decay_rate)
end

function trap_scattering_rates(beams, velocity, field, trap)
    weights = map(laser -> trap_saturation(laser, velocity, field, trap), beams)
    return OOTPhysics.scattering_scale(sum(weights), decay_rate) .* weights
end

const COOLING_SPIN = let up = diagm(1=>sqrt.([3.0,4.0,3.0]))
    (complex.((up+up')/2), (up-up')/(2im), complex.(diagm([1.5,0.5,-0.5,-1.5])))
end
const SPIN_QUADRUPOLES = [(a*b+b*a)/2 for a in COOLING_SPIN,b in COOLING_SPIN]
const STRETCHED_STATES = map(COOLING_SPIN) do axis
    states = eigen(Hermitian(axis)).vectors
    (states[:,1], states[:,end])
end

has_tensor(::Nothing) = false
has_tensor(trap::OpticalTrap) = !iszero(trap.tensor_polarizability)

"""Tensor Stark Hamiltonian in angular-frequency units, in the m_z basis."""
function tensor_hamiltonian(position, trap)
    Q = OOTPhysics.polarization_quadrupole(trap.pairs, position)
    F = trap.excited.F
    scale = -3trap.tensor_polarizability/(2C0*OOTPhysics.EPS0*OOTPhysics.HBAR*F*(2F-1))
    return scale * sum(Q[i,j]*SPIN_QUADRUPOLES[i,j] for i in 1:3,j in 1:3)
end

function tensor_spectrum(position, trap)
    H = tensor_hamiltonian(position, trap)
    field = trap_field(position, trap)
    return ntuple(3) do axis
        # A stretched level must recover the effective unit Zeeman shift
        # when the tensor coupling vanishes, as in the original rate model.
        projection = zeeman_projection(field, trap, axis)
        spectrum = eigen(Hermitian(H + (projection/trap.excited.F)*COOLING_SPIN[axis]))
        shifts = Tuple(spectrum.values)
        weights = map(state -> Tuple(abs2.(spectrum.vectors' * state)), STRETCHED_STATES[axis])
        return (; shifts, weights)
    end
end

function tensor_scattering_rates(beams, velocity, spectrum)
    weights = map(beams) do laser
        line = spectrum[laser.axis]
        helicity = laser.polarization === RIGHT_CIRCULAR ? 2 : 1
        delta = 2π * (laser.frequency - resonance) -
                (2π * laser.frequency / C0) * laser.direction * velocity[laser.axis]
        s = laser.intensity / cooling_saturation_intensity
        sum(line.weights[helicity] .* map(shift ->
            OOTPhysics.detuned_saturation(delta-shift,s,decay_rate), line.shifts))
    end
    return OOTPhysics.scattering_scale(sum(weights), decay_rate) .* weights
end

# Thin a Poisson process bounded by each beam's isolated on-resonance rate.
# Evaluate Doppler shifts at each event. Hold dressed spectra fixed within a time step.
function trap_step(position, momentum, config, rng)
    remaining = config.time_step
    gravity = (config.mass * config.gravity, 0.0, 0.0)
    conservative = has_conservative_force(config.trap)
    force = conservative ? gravity .+ vector_stark_force(position, config.trap) : gravity
    beams = config.molasses_lasers
    bounds = map(laser -> OOTPhysics.effective_rate(0.0, laser.intensity / cooling_saturation_intensity,
                                                   decay_rate), beams)
    total = sum(bounds)
    spectrum = has_tensor(config.trap) && total > 0 ? tensor_spectrum(position, config.trap) : nothing
    while remaining > 0
        wait = iszero(total) ? Inf : randexp(rng) / total
        dt = min(wait, remaining)
        position = map((r,p,f) -> r + (p + f*dt/2)*dt/config.mass, position, momentum, force)
        if conservative
            next_force = gravity .+ vector_stark_force(position, config.trap)
            momentum = map((p,f,next) -> p + (f + next)*dt/2, momentum, force, next_force)
            force = next_force
        else
            momentum = map((p,f) -> p + f*dt, momentum, force)
        end
        remaining -= dt
        wait > dt && break

        threshold = rand(rng)*total
        index = 1
        while index < length(beams) && threshold >= bounds[index]
            threshold -= bounds[index]
            index += 1
        end
        laser = beams[index]
        velocity = momentum ./ config.mass
        rates = isnothing(spectrum) ?
                trap_scattering_rates(beams, velocity, trap_field(position, config.trap), config.trap) :
                tensor_scattering_rates(beams, velocity, spectrum)
        threshold < rates[index] || continue

        # A complete effective scattering cycle gives directed absorption recoil
        # and isotropic spontaneous recoil, with no resolved excited-state dwell.
        recoil = HPLANCK * laser.frequency / C0 * laser.direction
        momentum = Base.setindex(momentum, momentum[laser.axis] + recoil, laser.axis)
        direction = emission_direction(rng, 2rand(rng)-1)
        momentum = map((p,u) -> p - HPLANCK / molasses_wavelength * u, momentum, direction)
    end
    return position, momentum
end

function step(position, momentum, _state, config, rng)
    position, momentum = trap_step(position, momentum, config, rng)
    return position, momentum, 0
end

function local_mean_force(velocity::NTuple{3,Real}, config; position=(0.0, 0.0, 0.0))
    force = [config.mass * config.gravity, 0.0, 0.0]
    if has_conservative_force(config.trap)
        force .+= vector_stark_force(position, config.trap)
    end
    rates = has_tensor(config.trap) ?
            tensor_scattering_rates(config.molasses_lasers, velocity, tensor_spectrum(position, config.trap)) :
            trap_scattering_rates(config.molasses_lasers, velocity, trap_field(position, config.trap), config.trap)
    for (laser, rate) in zip(config.molasses_lasers, rates)
        recoil = HPLANCK * laser.frequency / C0 * laser.direction
        force[laser.axis] += recoil * rate
    end
    return Tuple(force)
end

"""Return stationary force, diagonal damping (kg/s), and the force position Jacobian (N/m)."""
function local_force_coefficients(config; position=(0.0,0.0,0.0), dv=1e-4, dx=1e-7)
    isfinite(dv) && dv > 0 || throw(ArgumentError("dv must be finite and positive"))
    isfinite(dx) && dx > 0 || throw(ArgumentError("dx must be finite and positive"))
    rest = (0.0, 0.0, 0.0)
    force = local_mean_force(rest, config; position)
    beta = ntuple(3) do axis
        velocity = ntuple(i -> i == axis ? dv : 0.0, 3)
        -(local_mean_force(velocity, config; position)[axis] -
          local_mean_force(map(-, velocity), config; position)[axis]) / (2dv)
    end
    jacobian = zeros(3,3)
    if !isnothing(config.trap)
        for axis in 1:3
            offset = ntuple(i -> i == axis ? dx : 0.0, 3)
            positive = local_mean_force(rest, config; position=position .+ offset)
            negative = local_mean_force(rest, config; position=position .- offset)
            jacobian[:,axis] .= (positive .- negative) ./ (2dx)
        end
    end
    return (; force, beta, position_jacobian=jacobian)
end

function cloud_summary(positions, momenta, mass)
    speeds = [norm(p) / mass for p in momenta]
    temperature_xyz = ntuple(3) do axis
        velocities = [p[axis] / mass for p in momenta]
        mass * var(velocities; corrected=false) / k_B
    end
    radii = norm.(positions)
    closest_half = partialsort(radii, 1:cld(length(radii), 2))
    return (median_distance=median(radii),
            rms_position=sqrt(mean(abs2, radii)),
            closest_half_rms_position=sqrt(mean(abs2, closest_half)),
            average_position=mean(radii),
            median_absolute_position=median(abs(p[1]) for p in positions),
            average_speed=mean(speeds),
            rms_speed=sqrt(mean(abs2, speeds)),
            temperature_xyz=temperature_xyz,
            kinetic_temperature=mean(temperature_xyz))
end

"""
    simulate(config=initialize_oot(); rng=Random.default_rng(), initial_positions=nothing, yield_interval=0)

Run a fresh cloud and return histories grouped by atom, final phase-space data,
escape flags, and cloud statistics. Each atom has its own recorded times.
Positions and momenta are (x, y, z) tuples, in m and kg·m/s.
The three-dimensional kinetic temperature is the mean of the three axis temperatures. Internal
state histories contain zeros because the scattering model has no internal state labels.
Pass a seeded RNG for reproducible runs. Supply one finite (x, y, z) position
per atom via `initial_positions` to override the initial Gaussian cloud. A positive
`yield_interval` lets other tasks run after that many time steps.
"""
function simulate(config=initialize_oot(); rng::AbstractRNG=Random.default_rng(),
                  initial_positions=nothing, yield_interval::Integer=0)
    atoms = 1:config.atom_count
    positions = if isnothing(initial_positions)
        [ntuple(_ -> config.initial_spread * randn(rng), 3) for _ in atoms]
    else
        supplied = collect(initial_positions)
        length(supplied) == config.atom_count &&
            all(p -> p isa Union{Tuple,AbstractVector} && length(p) == 3 &&
                     all(x -> x isa Real && isfinite(Float64(x)), p), supplied) ||
            throw(ArgumentError("initial_positions must contain one finite (x, y, z) position per atom"))
        NTuple{3,Float64}[Tuple(p) for p in supplied]
    end
    momentum_spread = sqrt(config.mass * k_B * config.initial_temperature)
    momenta = [ntuple(_ -> momentum_spread * randn(rng), 3) for _ in atoms]
    states = zeros(Int, config.atom_count)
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
        if yield_interval > 0 && i % yield_interval == 0
            yield()
        end
    end

    final = cloud_summary(positions, momenta, config.mass)
    return (; config, times, trajectories, momentum_history, state_history,
            positions, momenta, states, escaped, initial, final,
            duration=config.total_steps * config.time_step,
            retained_fraction=count(!, escaped) / config.atom_count)
end

"""Plot the three independent position traces. Optional well boundary is in metres."""
function plot_trajectories(result; well_half_width=nothing)
    count = result.config.atom_count
    figure = Figure(size=(1050, 900))
    axes = map(enumerate(("x", "y", "z"))) do (i, coordinate)
        Axis(figure[i, 1]; xlabel=i == 3 ? "Time (s)" : "",
             ylabel="$coordinate (mm)", title=i == 1 ? "$count-atom trajectories" : "",
             xticklabelsvisible=i == 3)
    end
    linkxaxes!(axes...)
    for (i, ax) in enumerate(axes)
        hlines!(ax, [0.0]; color=:gray)
        if !isnothing(well_half_width)
            hlines!(ax, [-1e3well_half_width, 1e3well_half_width]; color=:gray, linestyle=:dash)
        end
        for (j, trajectory) in enumerate(result.trajectories)
            points = [position[i] * 1e3 for position in trajectory]
            times = result.times[j]
            color = result.escaped[j] ? :firebrick : :steelblue
            lines!(ax, times, points; color=(color, 0.4), linewidth=1.2)
            scatter!(ax, [last(times)], [last(points)]; color, markersize=4)
        end
    end
    endpoint_legend(figure[4, 1])
    return figure
end

function update_trajectory_plot!(paths, endpoints, axis, result)
    for (i, trajectory) in enumerate(result.trajectories)
        points = [Point3f((1e6 .* position)...) for position in trajectory]
        paths[i][] = points
        endpoints[i][] = points[end:end]
    end
    autolimits!(axis)
end

function trajectory_axis(layout, count; positions_only=Observable(false), replaying=Observable(false))
    axis = Axis3(layout; xlabel="x (µm)", ylabel="y (µm)", zlabel="z (µm)",
                 title="$count atom trajectories", aspect=:data)
    show_paths = lift((positions,playing) -> !positions && !playing, positions_only,replaying)
    show_starts = lift((positions,playing) -> positions && !playing, positions_only,replaying)
    show_endpoints = lift(!, replaying)
    palette = Makie.wong_colors()
    paths = [Observable(Point3f[]) for _ in 1:count]
    endpoints = [Observable(Point3f[]) for _ in 1:count]
    replay_points = [Observable(Point3f[]) for _ in 1:count]
    for i in 1:count
        color = palette[mod1(i, length(palette))]
        lines!(axis, paths[i]; color, linewidth=1.5, visible=show_paths)
        starts = lift(points -> first(points, min(1, length(points))), paths[i])
        scatter!(axis, starts; color, marker=:xcross, markersize=10, visible=show_starts)
        scatter!(axis, endpoints[i]; color, markersize=7, visible=show_endpoints)
        scatter!(axis, replay_points[i]; color, markersize=8, visible=replaying)
    end
    return (; paths, endpoints, replay_points, axis)
end

"""Plot atom paths in three dimensions, in micrometres."""
function plot_trajectories_3d(result)
    figure = Figure(size=(950, 800))
    plot = trajectory_axis(figure[1, 1], result.config.atom_count)
    update_trajectory_plot!(plot.paths, plot.endpoints, plot.axis, result)
    return figure
end

# A random direction and a cube-root radial draw give uniform volume density.
function central_load_positions(rng, atom_count, radius)
    return map(1:atom_count) do _
        direction = ntuple(_ -> randn(rng), 3)
        direction .* (radius * cbrt(rand(rng)) / norm(direction))
    end
end

function trajectory_viewer(; total_steps=25_000)
    count = 20
    figure = Figure(size=(1080, 850))
    controls = GridLayout(figure[1, 1])
    display_controls = GridLayout(controls[2, 1:10]; tellwidth=false)
    positions_only = Toggle(display_controls[1, 1]; active=false)
    Label(display_controls[1, 2], "Start/end only (× start, ● end)")
    replaying = Observable(false)
    replay_label = lift(active -> active ? "Stop replay" : "Replay", replaying)
    replay = Button(display_controls[1, 3]; label=replay_label)
    replay_time = Label(display_controls[1, 4], ""; width=110)
    plot = trajectory_axis(figure[2, 1], count; positions_only=positions_only.active, replaying)
    history = Ref{Union{Nothing,Vector{Vector{Float64}}}}(nothing)
    replay_generation = Ref(0)
    angle = Observable(first(OOTPhysics.DEFAULT_PAIRS).half_angle)
    alpha = Observable(OOTPhysics.DEFAULT_EXCITED.alpha_v)
    running = Ref(false)
    angle_label = lift(x -> "θᵦ $(round(1e3x; sigdigits=4)) mrad", angle)
    alpha_label = lift(x -> "αᵥ $(round(x; sigdigits=4)) SI", alpha)
    status = Label(figure[3, 1], ""; tellwidth=false)
    angle_down = Button(controls[1, 1]; label="−")
    Label(controls[1, 2], angle_label; width=145)
    angle_up = Button(controls[1, 3]; label="+")
    alpha_down = Button(controls[1, 4]; label="−")
    Label(controls[1, 5], alpha_label; width=175)
    alpha_up = Button(controls[1, 6]; label="+")
    conservative = Menu(controls[1, 7];
                        options=[("Stark force off", :off), ("Fixed ground state", :ground),
                                 ("Fixed excited state", :excited)], default="Stark force off")
    tensor = Toggle(controls[1, 8]; active=false)
    Label(controls[1, 9], "Tensor")
    reload = Button(controls[1, 10]; label="Reload")
    on(tensor.active) do _
        running[] || (status.text[] = "Press Reload to apply these settings.")
    end
    on(conservative.selection) do _
        running[] || (status.text[] = "Press Reload to apply these settings.")
    end

    for (button, value, factor, lower, upper) in
        ((angle_down, angle, 0.8, 1e-6, π/2), (angle_up, angle, 1.25, 1e-6, π/2),
         (alpha_down, alpha, 0.8, 1e-40, 1e-28), (alpha_up, alpha, 1.25, 1e-40, 1e-28))
        on(button.clicks) do _
            running[] && return
            value[] = clamp(value[] * factor, lower, upper)
            status.text[] = "Press Reload to apply these settings."
        end
    end
    function stop_replay()
        replay_generation[] += 1
        replaying[] = false
        replay_time.text[] = ""
    end

    on(replay.clicks) do _
        if replaying[]
            stop_replay()
            return
        end
        times = history[]
        (running[] || isnothing(times)) && return
        duration = maximum(last, times)
        iszero(duration) && return
        replay_generation[] += 1
        generation = replay_generation[]
        for i in eachindex(times)
            plot.replay_points[i][] = [first(plot.paths[i][])]
        end
        replaying[] = true
        @async begin
            start = time_ns()
            while generation == replay_generation[]
                fraction = min((time_ns()-start)/4e9, 1.0)
                t = fraction * duration
                for i in eachindex(times)
                    frame = searchsortedlast(times[i],t)
                    plot.replay_points[i][] = [plot.paths[i][][frame]]
                end
                replay_time.text[] = "$(round(t; digits=3)) s"
                fraction == 1 && break
                sleep(1/30)
            end
            generation == replay_generation[] && stop_replay()
        end
    end

    on(reload.clicks) do _
        running[] && return
        stop_replay()
        running[] = true
        status.text[] = "Simulating atom trajectories…"
        half_angle, alpha_v = angle[], alpha[]
        conservative_force = conservative.selection[]
        tensor_polarizability = tensor.active[] ? 3.0e-37 : 0.0
        @async try
            pairs = OOTPhysics.mirrored_pairs(; half_angle)
            excited = OOTPhysics.Manifold(; alpha_v, gF=0.995, F=1.5, mF=1.5)
            config = initialize_oot(; atom_count=count, optical_trap=true, auxiliary_pairs=pairs,
                                    excited_manifold=excited, initial_temperature=10e-6,
                                    conservative_force, tensor_polarizability, total_steps, record_interval=5)
            well_half_width = first(pairs).beam.wavelength / (4sin(half_angle))
            rng = Random.default_rng()
            initial_positions = central_load_positions(rng, count, 0.7 * well_half_width)
            result = simulate(config; rng, initial_positions, yield_interval=100)
            update_trajectory_plot!(plot.paths, plot.endpoints, plot.axis, result)
            history[] = result.times
            contained = Base.count(result.trajectories) do trajectory
                all(p -> all(x -> abs(x) <= well_half_width, p), trajectory)
            end
            final = result.final
            temperature = @sprintf("%#.3g µK", 1e6 * final.kinetic_temperature)
            rms_position = @sprintf("%#.3g µm", 1e6 * final.closest_half_rms_position)
            average_position = @sprintf("%#.3g µm", 1e6 * final.average_position)
            status.text[] = "$contained / $count stayed in the central well · $(result.duration) s · Final T = $temperature · Closest-half RMS radius = $rms_position"
            println("Final T = ", temperature)
            println("Final RMS position (closest half) = ", rms_position)
            println("Final average position (mean radius) = ", average_position)
        catch err
            status.text[] = sprint(showerror, err)
        finally
            running[] = false
        end
    end
    return (; figure, reload, angle_down, angle_up, alpha_down, alpha_up, angle, alpha, conservative, tensor, positions_only, replay, replaying, replay_time, status, plot, running)
end

function endpoint_legend(layout)
    colors = [MarkerElement(color=:steelblue, marker=:circle),
              MarkerElement(color=:firebrick, marker=:circle)]
    Legend(layout, colors, ["Inside simulation boundary", "Escaped"]; orientation=:horizontal)
end

"""Build position–time panels for x, y, and z, plus x phase space and final x positions."""
function plot_results(result)
    trajectories = plot_trajectories(result)
    phase_space = Figure(size=(950, 620))
    phase = Axis(phase_space[1, 1]; title="x phase space", xlabel="x (mm)", ylabel="vₓ (m/s)")
    final_positions = Figure()
    final = Axis(final_positions[1, 1]; title="Final positions of $(result.config.atom_count) atoms",
                 xlabel="x (m)", ylabel="Atom index")
    hlines!(phase, [0.0]; color=:gray, linestyle=:dash)
    vlines!(final, [0.0]; color=:gray)
    for (j, trajectory) in enumerate(result.trajectories)
        color = result.escaped[j] ? :firebrick : :steelblue
        x = first.(trajectory) .* 1e3
        vx = first.(result.momentum_history[j]) ./ result.config.mass
        lines!(phase, x, vx; color=(color, 0.35), linewidth=1.2)
        scatter!(phase, [last(x)], [last(vx)]; color, markersize=5)
        scatter!(final, [result.positions[j][1]], [j]; color)
    end
    endpoint_legend(phase_space[2, 1])
    return (; trajectories, phase_space, final_positions)
end

end # module OOT

if abspath(PROGRAM_FILE) == (@__FILE__)
    import GLMakie

    GLMakie.activate!()
    viewer = OOT.trajectory_viewer()
    screen = display(GLMakie.Screen(; title="OOT atom trajectories"), viewer.figure)
    viewer.reload.clicks[] = 1
    wait(screen)
end
