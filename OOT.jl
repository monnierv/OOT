if !isdefined(@__MODULE__, :Atom)
    include(joinpath(@__DIR__, "Atom.jl"))
end
if !isdefined(@__MODULE__, :Polarizability)
    include(joinpath(@__DIR__, "Polarizability.jl"))
end

module OOT

using Random
using LinearAlgebra
using Statistics
using Printf
using CairoMakie

export initialize_oot, simulate, plot_results, LaserParams

using ..Atom
using ..Polarizability: polarizabilities
using ..OpticalPhysics
using ..OpticalPhysics: gaussian_envelope, rayleigh_range, ILLUSTRATIVE_VECTOR_POLARIZABILITY

export local_force_coefficients, conservative_potential

const default_mass = YB171.mass_kg
const cooling_line = YB171.lines[1]
const cooling_upper = first(s for s in YB171.states if s.manifold_id == 3 && s.two_f == 3)
const resonance = cooling_line.freq / (2π) + cooling_upper.energy
const molasses_wavelength = C0 / resonance
const polarizability_wavelength = 1000e-9
const decay_rate = cooling_line.decay_rate
const cooling_saturation_intensity = saturation_intensity(molasses_wavelength, decay_rate)
const k_B = KB

# Internal state indices. The first two are ground, the next four excited.
const TWO_M = (-1, 1, -3, -1, 1, 3)
const F_LEVEL = (0.5, 0.5, 1.5, 1.5, 1.5, 1.5)
const RIGHT_CIRCULAR = :right_circular
const LEFT_CIRCULAR = :left_circular
const MODEL_GROUND_LANDE = -0.000536
const MODEL_EXCITED_LANDE = 0.995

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
    fictitious_sigma::Float64
    fictitious_intensity::Float64
    transverse_fictitious_intensity::Float64
    crossing_half_angle::Float64
    grating_wavevector::Float64
    polarizabilities::NTuple{2,NTuple{3,Float64}}
    ground_referenced_field::Bool
    gravity::Float64
    auxiliary_peak_scattering::Float64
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
`initial_temperature` in K, and `crossing_half_angle` in radians.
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

Three independent 1000 nm Gaussian beam pairs cross at the origin and
produce orthogonal gratings along x, y, and z. Each uses the same crossing
half-angle. `fictitious_intensity` is the combined waist intensity of the
x pair, and `transverse_fictitious_intensity` sets it for each of the y and z
pairs (the default is the same intensity as x). The
waist radius (1/e² intensity) is twice `fictitious_sigma`. Intensity includes
Rayleigh spreading. Interference uses the plane-wave phase difference.
The default illustrative ground
vector polarizability is 10⁵ atomic units (1.64877727436e-36 SI).
The other coefficients default to zero and
can be supplied with `ground_scalar`, `excited_scalar`, `excited_vector` and
`excited_tensor`; the ground tensor vanishes for F=1/2. Set
`tabulated_auxiliary=true` to use the tabulated ¹⁷¹Yb E1 model instead of these
five supplied polarizability coefficients.
`auxiliary_peak_scattering` is an elastic peak rate per pair in s⁻¹; 0
disables it. `gravity` is the signed acceleration along x in m/s²; the default
is a horizontal axis. The 556 nm beams are treated as incoherent.
Circular molasses labels on the x pair denote Δm = ±1 relative to +x.
The diagonal auxiliary potential assumes a fixed quantization axis along x
and neglects transverse optical spin terms and coherences.

With `ground_referenced_field=true`, the supplied `vector_polarizability`
sets a common fictitious field through the ground level's Zeeman response.
The excited energy uses gF = 0.995 with the same field. Scattering detunings
then approximate the differential energy by the excited-state energy, while
each occupied state still feels its own conservative force.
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
    crossing_half_angle::Real=deg2rad(-0.01),
    fictitious_intensity::Real=50e3,
    transverse_fictitious_intensity::Real=fictitious_intensity,
    fictitious_sigma::Real=0.005,
    vector_polarizability::Real=ILLUSTRATIVE_VECTOR_POLARIZABILITY,
    ground_scalar::Real=0.0,
    excited_scalar::Real=0.0,
    excited_vector::Real=0.0,
    excited_tensor::Real=0.0,
    gravity::Real=0.0,
    tabulated_auxiliary::Bool=false,
    ground_referenced_field::Bool=false,
    auxiliary_peak_scattering::Real=0.0,
    lasers=nothing,
)
    atom_count > 0 && total_steps >= 0 && record_interval > 0 ||
        throw(ArgumentError("require atom_count > 0, total_steps ≥ 0, and record_interval > 0"))
    for (name, value) in pairs((; mass, time_step, escape_distance, fictitious_sigma))
        isfinite(value) && value > 0 || throw(ArgumentError("$name must be finite and positive"))
    end
    for (name, value) in pairs((; initial_temperature, initial_spread, fictitious_intensity,
                                 transverse_fictitious_intensity, auxiliary_peak_scattering))
        isfinite(value) && value >= 0 || throw(ArgumentError("$name must be finite and nonnegative"))
    end
    isfinite(crossing_half_angle) && abs(crossing_half_angle) <= π/2 ||
        throw(ArgumentError("crossing_half_angle must be between -π/2 and π/2 radians"))
    all(isfinite, (vector_polarizability, ground_scalar, excited_scalar, excited_vector,
                   excited_tensor, gravity)) || throw(ArgumentError("nonfinite Stark coefficient or gravity"))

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

    q = grating_wavevector(polarizability_wavelength, crossing_half_angle)
    alpha = if ground_referenced_field
        tabulated_auxiliary && throw(ArgumentError("the ground-referenced field uses the supplied vector polarizability"))
        iszero(excited_vector) || throw(ArgumentError("the common field determines the excited vector shift"))
        excited_coefficient = vector_polarizability *
            (MODEL_EXCITED_LANDE * F_LEVEL[3]) / (MODEL_GROUND_LANDE * F_LEVEL[1])
        ((ground_scalar, vector_polarizability, 0.0),
         (excited_scalar, excited_coefficient, excited_tensor))
    elseif tabulated_auxiliary
        omega = 2π * C0 / polarizability_wavelength
        (polarizabilities(YB171, first(YB171.states), omega),
         polarizabilities(YB171, cooling_upper, omega))
    else
        ((ground_scalar, vector_polarizability, 0.0),
         (excited_scalar, excited_vector, excited_tensor))
    end
    return OOTConfig{length(beams)}(beams, atom_count, mass, initial_temperature, initial_spread,
                                   time_step, total_steps, record_interval, escape_distance,
                                   fictitious_sigma, fictitious_intensity,
                                   transverse_fictitious_intensity, crossing_half_angle, q,
                                   alpha, ground_referenced_field, gravity, auxiliary_peak_scattering)
end

auxiliary_profile(x::Real, config) = auxiliary_profile((x, 0.0, 0.0), config)
auxiliary_profile(x, y, config, half_angle, wavevector) =
    auxiliary_profile((x, y, 0.0), config, half_angle, wavevector)

# The x-z components of the propagation and transverse axes are (s, c)
# and (c, -s). The other beam uses -s. The common waist is at the origin.
function beam_envelope(position, s, c, waist, rayleigh)
    x, y, z = position
    longitudinal = s * x + c * z
    transverse = c * x - s * z
    envelope, axial, radial = gaussian_envelope(longitudinal, transverse^2 + y^2, waist, rayleigh)
    gradient = (s * axial + 2c * transverse * radial, 2y * radial,
                c * axial - 2s * transverse * radial)
    return envelope, gradient
end

# (grating axis, transverse s-polarization axis, propagation bisector).
# The z pair uses -y for its local s polarization to complete a right-handed frame.
const AUXILIARY_FRAMES = ((1, 2, 3), (2, 3, 1), (3, 2, 1))

function auxiliary_pair_profile(position, frame, config, s, c, waist, rayleigh, wavevector)
    a, b, d = frame
    coords = (position[a], position[b], position[d])
    s_beam, s_gradient = beam_envelope(coords, s, c, waist, rayleigh)
    p_beam, p_gradient = beam_envelope(coords, -s, c, waist, rayleigh)
    pair_intensity = a == 1 ? config.fictitious_intensity : config.transverse_fictitious_intensity
    peak = pair_intensity / 2
    envelope = (s_beam + p_beam) / 2
    intensity = pair_intensity * envelope
    to_lab(v) = ntuple(i -> i == a ? v[1] : i == b ? v[2] : v[3], 3)
    gradient = to_lab(map((u, v) -> peak * (u + v), s_gradient, p_gradient))

    # In local coordinates i(E* × E) points along (s, 0, -c).
    # Only the p beam projects onto the common lab x quantization axis.
    pi_projection2 = a == 1 ? c^2 : s^2
    pi_intensity = peak * pi_projection2 * p_beam
    pi_gradient = to_lab(map(v -> peak * pi_projection2 * v, p_gradient))
    phase_sin, phase_cos = sincos(wavevector * coords[1])
    overlap = sqrt(s_beam) * sqrt(p_beam)
    spin_projection = a == 1 ? s : -c
    spin_amplitude = 2peak * spin_projection * overlap
    spin_intensity = spin_amplitude * phase_sin
    interference_gradient = iszero(overlap) ? (0.0, 0.0, 0.0) :
        map((u, v) -> (spin_intensity / 2) * (u / s_beam + v / p_beam),
            s_gradient, p_gradient)
    spin_gradient = to_lab((interference_gradient[1] + spin_amplitude * wavevector * phase_cos,
                            interference_gradient[2], interference_gradient[3]))
    return (; envelope, intensity, gradient, pi_intensity, pi_gradient,
            spin_intensity, spin_gradient, beam_envelopes=(s_beam, p_beam),
            beam_directions=(to_lab((s, 0.0, c)), to_lab((-s, 0.0, c))))
end

function auxiliary_profile(position::NTuple{3,Real}, config,
                           half_angle=config.crossing_half_angle, wavevector=config.grating_wavevector)
    s, c = sincos(half_angle)
    waist = 2 * config.fictitious_sigma
    rayleigh = rayleigh_range(waist, polarizability_wavelength)
    # Each pair is coherent internally. The pairs are independently summed.
    x, y, z = map(AUXILIARY_FRAMES) do frame
        auxiliary_pair_profile(position, frame, config, s, c, waist, rayleigh, wavevector)
    end
    return (; envelope=x.envelope + y.envelope + z.envelope, axial_overlap=x.envelope,
            intensity=x.intensity + y.intensity + z.intensity,
            gradient=map(+, x.gradient, y.gradient, z.gradient),
            pi_intensity=x.pi_intensity + y.pi_intensity + z.pi_intensity,
            pi_gradient=map(+, x.pi_gradient, y.pi_gradient, z.pi_gradient),
            spin_intensity=x.spin_intensity + y.spin_intensity + z.spin_intensity,
            spin_gradient=map(+, x.spin_gradient, y.spin_gradient, z.spin_gradient),
            beam_envelopes=(x.beam_envelopes..., y.beam_envelopes..., z.beam_envelopes...),
            beam_directions=(x.beam_directions..., y.beam_directions..., z.beam_directions...))
end

"""
    conservative_potential(x, y, z, state, config; crossing_half_angle=config.crossing_half_angle)
    conservative_potential(x, y, state, config; crossing_half_angle=config.crossing_half_angle)

Return the conservative energy in joules. Coordinates are in metres and
`state` is an index into `OOT.F_LEVEL` and `OOT.TWO_M`. Omitting z selects
the waist-plane slice.
"""
conservative_potential(x, y, state, config; kwargs...) =
    conservative_potential(x, y, 0.0, state, config; kwargs...)

function conservative_potential(x, y, z, state, config; crossing_half_angle=config.crossing_half_angle)
    wavevector = grating_wavevector(polarizability_wavelength, crossing_half_angle)
    profile = auxiliary_profile((x, y, z), config, crossing_half_angle, wavevector)
    energy, _ = potential_and_force(state, profile, config)
    return energy - config.mass * config.gravity * x
end

function potential_and_force(state, profile, config)
    F, m = F_LEVEL[state], TWO_M[state] / 2
    as, av, at = config.polarizabilities[state <= 2 ? 1 : 2]
    # The Stark energy is linear in intensity, projected spin intensity, and
    # π intensity. Differentiate each independently, even outside the overlap.
    base = stark_energy(as, 0.0, at, 1.0, F, m, 0.0, 0.0)
    spin = stark_energy(0.0, av, 0.0, 1.0, F, m, 1.0, 0.0)
    tensor_pi = stark_energy(0.0, 0.0, at, 1.0, F, m, 0.0, 1.0) -
                stark_energy(0.0, 0.0, at, 1.0, F, m, 0.0, 0.0)
    energy = base * profile.intensity + spin * profile.spin_intensity + tensor_pi * profile.pi_intensity
    force = map((g, gs, gp) -> -(base * g + spin * gs + tensor_pi * gp),
                profile.gradient, profile.spin_gradient, profile.pi_gradient)
    return energy, force
end

# |<1/2 m; 1 q | 3/2 m+q>|². The q labels are in the common x basis.
function line_strength(ground, excited)
    mg, me = TWO_M[ground], TWO_M[excited]
    q = (me - mg) ÷ 2
    abs(q) > 1 && return 0.0
    return q == 0 ? 2/3 : (2 + q * mg) / 3
end

function stimulated_rate(laser, x_velocity, differential_energy, strength)
    k = 2π * laser.frequency / C0
    delta = 2π * (laser.frequency - resonance) - k * laser.direction * x_velocity -
            differential_energy / HBAR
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
transition_energy(config, ground_energy, excited_energy) =
    config.ground_referenced_field ? excited_energy : excited_energy - ground_energy

function cooling_channels(state, velocity, profile, config)
    # Cache the energies once per atom and update the detuning for each beam.
    energies = ntuple(i -> first(potential_and_force(i, profile, config)), 6)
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
            difference = transition_energy(config, energies[ground], energies[excited])
            rate = stimulated_rate(laser, velocity[laser.axis], difference, strength * weight)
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
    while remaining > 0
        profile = auxiliary_profile(position, config)
        _, optical_force = potential_and_force(state, profile, config)
        force = (optical_force[1] + config.mass * config.gravity, optical_force[2], optical_force[3])
        channels = cooling_channels(state, momentum ./ config.mass, profile, config)
        optical_rate = sum(channel -> channel[2], channels; init=0.0)
        auxiliary_rate = config.auxiliary_peak_scattering * profile.envelope
        total_rate = optical_rate + auxiliary_rate
        wait = iszero(total_rate) ? Inf : randexp(rng) / total_rate
        dt = min(wait, remaining)
        position = map((r, p, f) -> r + (p + f * dt / 2) * dt / config.mass, position, momentum, force)
        momentum = map((p, f) -> p + f * dt, momentum, force)
        remaining -= dt
        wait > dt && break
        threshold = rand(rng) * total_rate
        if threshold >= optical_rate
            draw = rand(rng) * sum(profile.beam_envelopes)
            beam_index = lastindex(profile.beam_envelopes)
            for i in eachindex(profile.beam_envelopes)
                draw -= profile.beam_envelopes[i]
                draw < 0 || continue
                beam_index = i
                break
            end
            absorption = profile.beam_directions[beam_index]
            emission = emission_direction(rng, 2rand(rng) - 1)
            recoil = HPLANCK / polarizability_wavelength
            momentum = map((p, a, e) -> p + recoil * (a - e), momentum, absorption, emission)
            continue
        end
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
function stationary_force_components(position::NTuple{3,Real}, velocity::NTuple{3,Real}, config)
    profile = auxiliary_profile(position, config)
    generator = zeros(6, 6)
    conservative = zeros(3, 6)
    scattering = zeros(3, 6)
    for state in 1:6
        _, force = potential_and_force(state, profile, config)
        conservative[:, state] .= force
        for (target, rate, recoil, axis, _) in cooling_channels(state, velocity, profile, config)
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
    mean_conservative = conservative * populations
    mean_scattering = scattering * populations
    mean_conservative[1] += config.mass * config.gravity
    # Auxiliary scattering is elastic and independent of the internal state.
    for (weight, direction) in zip(profile.beam_envelopes, profile.beam_directions)
        recoil_rate = HPLANCK / polarizability_wavelength * config.auxiliary_peak_scattering * weight / 2
        for axis in 1:3
            mean_scattering[axis] += recoil_rate * direction[axis]
        end
    end
    return (; conservative=Tuple(mean_conservative), scattering=Tuple(mean_scattering))
end

function local_mean_force(position::NTuple{3,Real}, velocity::NTuple{3,Real}, config)
    forces = stationary_force_components(position, velocity, config)
    return map(+, forces.conservative, forces.scattering)
end

local_mean_force(x::Real, velocity::Real, config) =
    first(local_mean_force((x, 0.0, 0.0), (velocity, 0.0, 0.0), config))

"""Local stationary mean force (N), restoring κ (N/m), and damping β (kg/s) at `x` and zero velocity."""
function local_force_coefficients(config; x=0.0, dx=1e-7, dv=1e-4)
    dx > 0 && dv > 0 || throw(ArgumentError("finite-difference steps must be positive"))
    force = local_mean_force(x, 0.0, config)
    kappa = -(local_mean_force(x + dx, 0.0, config) -
              local_mean_force(x - dx, 0.0, config)) / (2dx)
    beta = -(local_mean_force(x, dv, config) - local_mean_force(x, -dv, config)) / (2dv)
    return (; force, kappa, beta)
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

function overlap_extent(config, extent, minimum_overlap)
    auxiliary_profile(extent, config).axial_overlap >= minimum_overlap && return extent
    left, right = 0.0, extent
    for _ in 1:50
        middle = (left + right) / 2
        if auxiliary_profile(middle, config).axial_overlap >= minimum_overlap
            left = middle
        else
            right = middle
        end
    end
    return left
end

"""Find conservative wells in the interval, optionally limited by relative beam overlap."""
function potential_minima(config, state, xmin, xmax; minimum_overlap=0.0)
    minima = Float64[]
    0 <= minimum_overlap <= 1 || throw(ArgumentError("minimum_overlap must be between 0 and 1"))
    extent = overlap_extent(config, max(abs(xmin), abs(xmax)), minimum_overlap)
    xmin, xmax = max(xmin, -extent), min(xmax, extent)
    no_auxiliary_light = iszero(config.fictitious_intensity) &&
                         iszero(config.transverse_fictitious_intensity)
    (no_auxiliary_light || xmin > xmax) && return minima

    force(x) = potential_and_force(state, auxiliary_profile(x, config), config)[2][1] +
               config.mass * config.gravity
    # Resolve both the grating and the smooth Gaussian envelope.
    period = 2π / abs(config.grating_wavevector)
    spacing = min(period, config.fictitious_sigma) / 24
    lo, hi = xmin - spacing, xmax + spacing
    steps = max(2, ceil(Int, (hi - lo) / spacing))
    previous_x, previous_force = lo, force(lo)
    for x in range(lo, hi; length=steps + 1)[2:end]
        current_force = force(x)
        iszero(current_force) && continue
        if previous_force > 0 && current_force < 0
            left, right = previous_x, x
            for _ in 1:40
                middle = (left + right) / 2
                if force(middle) > 0
                    left = middle
                else
                    right = middle
                end
            end
            root = (left + right) / 2
            tolerance = spacing * 2.0^-38
            if xmin - tolerance <= root <= xmax + tolerance
                push!(minima, clamp(root, xmin, xmax))
            end
        end
        previous_x, previous_force = x, current_force
    end
    return minima
end

"""
    plot_results(result; minimum_well_overlap=0.01)

Build and return three Makie figures. Call `display` or `save` on the figures
as needed. All figures project the motion onto x. Phase-space dots mark
on-axis wells where the relative auxiliary beam overlap exceeds
`minimum_well_overlap`.
"""
function plot_results(result; minimum_well_overlap=0.01)
    count = result.config.atom_count
    trajectories = Figure()
    ax = Axis(trajectories[1, 1]; title="$count-atom trajectories",
              xlabel="Time (s)", ylabel="x (m)")
    phase_space = Figure()
    phase = Axis(phase_space[1, 1]; title="Phase space", xlabel="x (m)", ylabel="vₓ (m/s)")
    final_positions = Figure()
    final = Axis(final_positions[1, 1]; title="Final positions of $count atoms",
                 xlabel="x (m)", ylabel="Atom index")
    θb = abs(result.config.crossing_half_angle)
    angle_label = if iszero(result.config.fictitious_intensity) &&
                     iszero(result.config.transverse_fictitious_intensity) &&
                     iszero(result.config.auxiliary_peak_scattering)
        "1000 nm beams off"
    else
        @sprintf("1000 nm pairs  ·  half-angle %.6g° (%.6g mrad)  ·  full angle %.6g°",
                 rad2deg(θb), 1e3 * θb, 2 * rad2deg(θb))
    end
    for fig in (trajectories, phase_space, final_positions)
        Label(fig[0, 1], angle_label)
    end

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
    xmin = min(0.0, minimum(minimum, trajectories_x))
    xmax = max(0.0, maximum(maximum, trajectories_x))
    has_wells = false
    for (state, color) in ((1, :purple), (2, :darkorange))
        wells = potential_minima(result.config, state, xmin, xmax;
                                 minimum_overlap=minimum_well_overlap)
        isempty(wells) && continue
        label = "mF = $(TWO_M[state] / 2)"
        hlines!(ax, wells; color=(color, 0.45), linewidth=1, label)
        scatter!(phase, wells, zeros(length(wells)); color, markersize=9,
                 strokecolor=:white, strokewidth=1, label)
        has_wells = true
    end
    if has_wells
        title = @sprintf("On-axis ground-state wells · ≥ %g%% peak overlap", 100 * minimum_well_overlap)
        axislegend(ax, title)
        axislegend(phase, title)
    end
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
