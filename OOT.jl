if !isdefined(@__MODULE__, :Atom)
    include(joinpath(@__DIR__, "Atom.jl"))
end
if !isdefined(@__MODULE__, :OpticalPhysics)
    include(joinpath(@__DIR__, "OpticalPhysics.jl"))
end
if !isdefined(@__MODULE__, :OOTPhysics)
    include(joinpath(@__DIR__, "OOTPhysics.jl"))
end
if !isdefined(@__MODULE__, :OpticalPumping)
    include(joinpath(@__DIR__, "OpticalPumping.jl"))
end
if !isdefined(@__MODULE__, :PolarizabilityExplorer)
    include(joinpath(@__DIR__, "PolarizabilityExplorer.jl"))
end
module OOT

using Random
using LinearAlgebra
using Statistics
using Printf
using CairoMakie

export initialize_oot, simulate, plot_trajectories, plot_trajectories_3d, plot_populations, plot_results, LaserParams, RepumpBeam

using ..Atom
using ..OpticalPhysics
import ..OOTPhysics
import ..OpticalPumping
import ..PolarizabilityExplorer

export local_force_coefficients

const default_mass = YB171.mass_kg
const cooling_line = YB171.lines[1]
const cooling_upper = first(s for s in YB171.states if s.manifold_id == 3 && s.two_f == 3)
const resonance = cooling_line.freq / (2π) + cooling_upper.energy
const molasses_wavelength = C0 / resonance
const decay_rate = cooling_line.decay_rate
const cooling_saturation_intensity = saturation_intensity(molasses_wavelength, decay_rate)
const k_B = KB
const DEFAULT_AUXILIARY_WAVELENGTH = 1479.7e-9
const COOLING_VECTOR_TENSOR_MODEL = PolarizabilityExplorer.polarizability_model(3, 3)

const RIGHT_CIRCULAR = :right_circular
const LEFT_CIRCULAR = :left_circular

struct LaserParams
    frequency::Float64
    intensity::Float64
    direction::Int
    polarization::Symbol
    axis::Int
    waist::Float64
    propagation_axis::NTuple{3,Float64}
    center::NTuple{3,Float64}
    jones::Union{Nothing,NTuple{3,ComplexF64}}

    function LaserParams(frequency, intensity, direction, polarization; axis::Integer=1, waist::Real=Inf,
                         propagation_axis=ntuple(i->Float64(i==axis),3), center=(0.,0.,0.), jones=nothing)
        direction in (-1, 1) || throw(ArgumentError("beam direction must be +1 or -1"))
        isfinite(frequency) && frequency > 0 && isfinite(intensity) && intensity >= 0 ||
            throw(ArgumentError("invalid beam frequency or intensity"))
        polarization in (RIGHT_CIRCULAR, LEFT_CIRCULAR) ||
            throw(ArgumentError("molasses polarization must be :right_circular or :left_circular"))
        axis in 1:3 || throw(ArgumentError("beam axis must be 1 (x), 2 (y), or 3 (z)"))
        waist > 0 || throw(ArgumentError("cooling waist radius must be positive"))
        length(propagation_axis)==3 && all(isfinite,propagation_axis) && norm(propagation_axis)>0 ||
            throw(ArgumentError("propagation_axis must be a finite, nonzero three-vector"))
        return new(frequency, intensity, direction, polarization, axis, waist,
                   Tuple(propagation_axis)./norm(propagation_axis),Tuple(center),jones)
    end
end

struct OpticalTrap{P,C,A}
    pairs::P
    excited::OOTPhysics.Manifold
    conservative_manifold::C
    tensor_polarizability::Float64
    available_tensor_polarizability::Float64
    ground_scalar::Float64
    excited_scalar::Float64
    pair_responses::A
    background_field::NTuple{3,Float64}
end

OpticalTrap(pairs,excited,conservative,tensor,available,ground_scalar,excited_scalar,responses) =
    OpticalTrap(pairs,excited,conservative,tensor,available,ground_scalar,excited_scalar,responses,(0.,0.,0.))

struct OOTConfig{N,T,P,L,R}
    molasses_lasers::NTuple{N,LaserParams}
    geometry::Symbol
    atom_count::Int
    mass::Float64
    initial_temperature::Float64
    initial_spread::Float64
    time_step::Float64
    total_steps::Int
    record_interval::Int
    escape_distance::Float64
    escape_half_width::Float64
    gravity::Union{Float64,NTuple{3,Float64}}
    trap::T
    pumping::P
    occupied_force::Bool
    stimulated_emission::Bool
    auxiliary_loss::L
    auxiliary_photon_scattering::Bool
    repumper::R
end

# A scalar gravity retains its historic direction along the original x grating.
# A vector is supplied directly in the configured spatial frame.
function gravity_vector(config)
    g = config.gravity
    g isa Tuple && return g
    a = (g,0.,0.)
    return config.geometry in (:transverse,:combined) ? OOTPhysics.to_cooling_frame(a) : a
end

# Modify the opposing pair most closely aligned with physical up. Use
# beam powers (intensity times waist squared), including unequal waists.
function vertical_cooling_lasers(beams,gravity,imbalance)
    isfinite(imbalance) && abs(imbalance)<=1 ||
        throw(ArgumentError("vertical_cooling_imbalance must be between −1 and 1"))
    iszero(imbalance) && return beams
    norm(gravity)>0 || throw(ArgumentError("nonzero cooling imbalance requires a gravity direction"))
    up=.-gravity./norm(gravity)
    projection=map(b->dot(laser_direction(b),up),beams)
    i=argmax(projection)
    projection[i]>0 || throw(ArgumentError("no upward cooling beam"))
    j=findfirst(b->b.axis==beams[i].axis && b.direction==-beams[i].direction,beams)
    !isnothing(j) && projection[j]<0 || throw(ArgumentError("no opposing downward cooling beam"))
    nominal=sum(k->beams[k].intensity*beams[k].waist^2,(i,j))/2
    return ntuple(length(beams)) do k
        b=beams[k]
        (k==i || k==j) || return b
        intensity=nominal*(1+(k==i ? imbalance : -imbalance))/b.waist^2
        LaserParams(b.frequency,intensity,b.direction,b.polarization;
                    b.axis,b.waist,b.propagation_axis,b.center,b.jones)
    end
end

function default_lasers(detuning, intensity, waist=OOTPhysics.DEFAULT_COOLING_WAIST; optical_trap=false)
    frequency = resonance + detuning
    return ntuple(6) do i
        axis = (i + 1) ÷ 2
        forward = isodd(i)
        plus = xor(forward,optical_trap)
        LaserParams(frequency, intensity, forward ? 1 : -1,
                    plus ? RIGHT_CIRCULAR : LEFT_CIRCULAR; axis, waist)
    end
end

auxiliary_beam(pair::OOTPhysics.BeamPair) = pair
auxiliary_beam(pair) = pair.beam
pair_wavelength(pair) = auxiliary_beam(pair).wavelength

function auxiliary_setup(pairs, wavelength, half_angle, excited, tensor_value, tensor_enabled)
    supplied = isnothing(pairs) ? nothing : Tuple(pairs)
    requested = isnothing(wavelength) ? nothing : Float64(wavelength)
    if !isnothing(requested)
        isfinite(requested) && requested > 0 ||
            throw(ArgumentError("auxiliary_wavelength must be positive and finite"))
    end
    active = isnothing(supplied) ?
        OOTPhysics.mirrored_pairs(; half_angle, wavelength=something(requested,DEFAULT_AUXILIARY_WAVELENGTH)) :
        supplied
    wavelengths = unique(map(pair_wavelength,active))
    isnothing(requested) || all(w -> isapprox(w,requested;rtol=1e-12),wavelengths) ||
        throw(ArgumentError("auxiliary_wavelength must match supplied beam pairs"))
    derive = isnothing(excited) || (tensor_enabled && isnothing(tensor_value))
    if length(wavelengths)>1 && derive
        throw(ArgumentError("derived polarizability requires a common auxiliary wavelength"))
    end
    lambda = isempty(wavelengths) ? something(requested,DEFAULT_AUXILIARY_WAVELENGTH) : first(wavelengths)
    atomic_response = derive ? PolarizabilityExplorer.polarizabilities(COOLING_VECTOR_TENSOR_MODEL,lambda*1e9) : nothing
    if !isnothing(atomic_response) && !all(isfinite,(atomic_response.vector,atomic_response.tensor))
        throw(ArgumentError("auxiliary wavelength lies inside the polarizability model's resonance exclusion"))
    end
    if isnothing(excited)
        template = OOTPhysics.DEFAULT_EXCITED
        excited = OOTPhysics.Manifold(; alpha_v=atomic_response.vector, template.gF,
                                      template.F, template.mF, template.axis)
    end
    available_tensor = isnothing(tensor_value) ?
        (isnothing(atomic_response) ? 0.0 : atomic_response.tensor) : Float64(tensor_value)
    applied_tensor = tensor_enabled || !isnothing(tensor_value) ? available_tensor : 0.0
    return active, excited, applied_tensor, available_tensor
end

"""
    initialize_oot(; kwargs...)

Use `geometry=:combined` for coherent angled pairs plus six incoherent,
displaced circular beams. `auxiliary_power` controls the angled family and
`displaced_power`, `displaced_waist`, and `displaced_separation` configure the
displaced family. Set either family’s power to zero for a single-family control.
Use `vertical_cooling_imbalance` to redistribute power within the cooling pair
most closely aligned with gravity, keeping its total power fixed.
The cooling helicities are derived from the sign of the combined excited-state
vector-Stark gradient along each cooling axis, which is restoring for red
detuning. At every archived operating point this gives (+, −, −). The geometry models
both auxiliary families in the Stark Hamiltonian and optional auxiliary scattering.

Use `geometry=:transverse` for the three frequency-offset auxiliary pairs,
Cartesian cooling axes and the provisional 1539.1 nm default (6.6 GHz blue of ³D₁;
the combined geometry keeps 1479.734 nm). This selects local optical
pumping, stimulated emission, tensor shifts, and occupied-state conservative
forces. The defaults are 18.7 mW total auxiliary power (the 1479.734 nm / 51.5 mW
gradient), a 200 µm waist radius, a 10 mrad half-angle, +333 kHz bare cooling detuning, 20 atoms at 10 µK, and 250 ms with a 10 µs timestep. In `simulate`,
transverse atoms without supplied positions load uniformly in a central sphere
of radius 0.7 times the cell half-width. Select `geometry=:longitudinal` for
the original mirrored geometry. Leaving `geometry` unspecified preserves the
existing molasses-only API default.
Set `auxiliary_photon_scattering=true` with local optical pumping to
sample weak auxiliary scattering, decay and recoil. Shelved atoms continue
moving with or without `metastable_repumping`. The older
`auxiliary_scattering_loss` setting retains its loss-only behavior.



Build a reusable simulation configuration. All inputs are optional. Lengths are
in m, times in s, intensities in W/m², `detuning` in Hz, `mass` in kg,
and `initial_temperature` in K.
`initial_spread` is the standard deviation of each initial Cartesian coordinate.
Each velocity component is drawn from a Gaussian with standard deviation
0.25 m/s at the default temperature. Atoms escape when their distance from
the origin exceeds `escape_distance`. With auxiliary beams on, atoms also
escape if any Cartesian coordinate exceeds the smallest auxiliary waist
radius in magnitude. Set `auxiliary_waist_cutoff=false` to bypass that check.

By default, 556 nm molasses has a counterpropagating pair along each
Cartesian axis. Supply `lasers` to override the shared `detuning` and
`beam_intensity` with one or more complete pairs of
`LaserParams(frequency_hz, intensity, direction, polarization; axis=1)`.
Default beams have peak saturation 0.75 and a 5 mm waist radius. Their
intensities follow a transverse Gaussian. Set `beam_waist=Inf` for uniform
intensity. Explicit `LaserParams` beams are uniform unless given a waist.
Scattering uses detuning-weighted cross-saturation with no resolved magnetic sublevels.

Gravity is an optional acceleration along x in m/s².

The 556 nm beams use the same effective scattering model as the visualizer.
Set `optical_trap=true` to add the mirrored 1000 nm geometry and its projected
excited-state Zeeman shifts to the Doppler detunings. The scattering detuning
uses an effective unit magnetic projection per helicity.
Set `auxiliary_wavelength` in metres (default 1479.7 nm). OOT evaluates
the recorded-line vector and tensor polarizabilities once at that wavelength.
Enable the derived tensor term with `tensor_enabled=true`. Supply
`auxiliary_pairs` for custom geometry, or `excited_manifold` and
`tensor_polarizability` for explicit coupling overrides. The mirrored geometry has a zero-field crossing at
the origin. Set `conservative_force=:ground` or `:excited` to apply the full
3D vector Stark gradient for that fixed manifold and its selected mF.
The default is `:off`. The fixed-manifold force is independent of the
scattering cycle, which does not resolve internal-state populations.
Set `tensor_polarizability` (SI) to include a flat excited-state tensor response
in scattering. The F=3/2 eigenstates redistribute each beam's stretched-state
oscillator strength. The projected vector detuning convention is retained.
Tensor spectra update once per time step. Doppler shifts update at each event.

Set `optical_pumping=true` for state-resolved Monte Carlo dynamics using
shared local Stark eigenstates. Supply flat scalar polarizabilities in SI
(default zero). The ground F=1/2 tensor term vanishes. The local model
retains internal spin coherences but treats optical driving as incoherent
rate jumps. Stark matrices and their force gradients are held fixed within
one mechanical step. Spontaneous recoil is isotropic. For comparison only,
`pumping_basis=:fixed_x` selects the previous fixed-axis model.
With pumping, `conservative_force=:occupied` applies the force of the
current internal state. Stimulated emission is enabled by default for the
`:transverse` and `:combined` geometries and disabled otherwise. Without it,
the rate model does not saturate correctly. Set `stimulated_emission` explicitly to override.
Enable `auxiliary_scattering_loss=true` with local optical pumping to
sample metastable loss from the actual excited-state exposure. Auxiliary
light excites ³P₁ to (6s5d)³D₁ and ³D₂; decays reach ³P₀ and ³P₂ by the
recorded branching ratios.
Set `metastable_repumping=true` to retain ³P₂ atoms while a 496.83 nm
`RepumpBeam` drives explicit hyperfine and magnetic-sublevel jumps, and
`clock_repumping=true` to repump ³P₀ on the 1388.8 nm ³P₀ → ³D₁ line
(`clock_repump_beam`, default `clock_repump_beam()` geometry). Either can be
enabled alone; a dark manifold without a repumper is permanent loss.
"""
function initialize_oot(;
    geometry::Union{Nothing,Symbol}=nothing,
    atom_count::Integer=20,
    mass::Real=default_mass,
    initial_temperature::Real=geometry in (:transverse,:combined) ? 10e-6 : mass * 0.25^2 / k_B,
    initial_spread::Real=0.002,
    time_step::Real=1e-5,
    total_steps::Integer=geometry in (:transverse,:combined) ? 25_000 : 100_000,
    record_interval::Integer=10,
    escape_distance::Real=0.01,
    auxiliary_waist_cutoff::Bool=geometry!==:combined,
    detuning::Real=geometry===:combined ? -3248.2e3 : geometry===:transverse ? TRANSVERSE_DETUNING : -120e3,
    beam_intensity::Real=OOTPhysics.DEFAULT_COOLING_SATURATION*cooling_saturation_intensity,
    beam_waist::Real=OOTPhysics.DEFAULT_COOLING_WAIST,
    gravity::Union{Real,NTuple{3,Real}}=0.0,
    lasers=nothing,
    vertical_cooling_imbalance::Real=0.,
    optical_trap::Bool=!isnothing(geometry),
    auxiliary_pairs=nothing,
    auxiliary_wavelength::Union{Nothing,Real}=nothing,
    auxiliary_power::Real=geometry===:transverse ? TRANSVERSE_POWER : geometry===:combined ? COMBINED_REFERENCE_POWER : 12.877e-3,
    auxiliary_waist::Union{Nothing,Real}=nothing,
    displaced_power::Real=geometry===:combined ? 412e-3 : 0.,
    displaced_waist::Real=500e-6,
    displaced_separation::Real=200e-6,
    auxiliary_half_angle::Union{Nothing,Real}=nothing,
    excited_manifold::Union{Nothing,OOTPhysics.Manifold}=nothing,
    conservative_force::Symbol=geometry in (:transverse,:combined) ? :occupied : :off,
    tensor_polarizability::Union{Nothing,Real}=nothing,
    tensor_enabled::Bool=geometry in (:transverse,:combined),
    optical_pumping::Bool=geometry in (:transverse,:combined),
    pumping_basis::Symbol=:local,
    stimulated_emission::Bool=geometry in (:transverse,:combined),
    auxiliary_scattering_loss::Bool=false,
    auxiliary_photon_scattering::Bool=false,
    metastable_repumping::Bool=false,
    repump_beam=nothing,
    clock_repumping::Bool=false,
    clock_repump_beam=nothing,
    ground_scalar_polarizability::Real=0.0,
    excited_scalar_polarizability::Real=0.0,
)
    atom_count > 0 && total_steps >= 0 && record_interval > 0 ||
        throw(ArgumentError("require atom_count > 0, total_steps ≥ 0, and record_interval > 0"))
    for (name, value) in pairs((; mass, time_step, escape_distance))
        isfinite(value) && value > 0 || throw(ArgumentError("$name must be finite and positive"))
    end
    for (name, value) in pairs((; initial_temperature, initial_spread))
        isfinite(value) && value >= 0 || throw(ArgumentError("$name must be finite and nonnegative"))
    end
    (gravity isa Real ? isfinite(gravity) : all(isfinite,gravity)) || throw(ArgumentError("gravity must be finite"))

    geometry in (nothing,:longitudinal,:transverse,:combined) ||
        throw(ArgumentError("geometry must be :combined, :transverse or :longitudinal"))
    transverse = geometry in (:transverse,:combined)
    transverse || isnothing(auxiliary_waist) ||
        throw(ArgumentError("auxiliary_waist is supported for the transverse geometry"))
    combined = geometry===:combined
    !combined && !iszero(displaced_power) && throw(ArgumentError("displaced_power requires geometry=:combined"))
    displaced = ()
    pair_responses = nothing
    if transverse
        optical_trap && optical_pumping && pumping_basis===:local ||
            throw(ArgumentError("the transverse geometry requires the trap and local optical pumping"))
        all(isnothing,(auxiliary_pairs,excited_manifold,tensor_polarizability)) &&
            iszero(ground_scalar_polarizability) && iszero(excited_scalar_polarizability) ||
            throw(ArgumentError("the transverse geometry derives its Stark responses per auxiliary pair"))
        lambda = something(auxiliary_wavelength,combined ? COMBINED_WAVELENGTH : TRANSVERSE_WAVELENGTH)
        angle = something(auxiliary_half_angle,TRANSVERSE_HALF_ANGLE)
        0<angle<=π/2 || throw(ArgumentError("the transverse half-angle must be in (0, π/2]"))
        combined && !(isfinite(auxiliary_power) && auxiliary_power>=0) &&
            throw(ArgumentError("combined angled power must be nonnegative and finite"))
        reference_power=combined && iszero(auxiliary_power) ? COMBINED_REFERENCE_POWER : auxiliary_power
        trap_pairs,pair_responses = transverse_setup(lambda,angle,reference_power;
            waist=something(auxiliary_waist,combined ? 100e-6 : TRANSVERSE_WAIST))
        if combined
            if !iszero(displaced_power)
                displaced=displaced_operators(trap_pairs,lambda,displaced_power,displaced_waist,displaced_separation)
            end
            if iszero(auxiliary_power)
                trap_pairs=OOTPhysics.transverse_pairs(;wavelength=lambda,half_angle=angle,power_scale=0.,
                    waists=(something(auxiliary_waist,100e-6),something(auxiliary_waist,100e-6)))
            end
        end
        template = OOTPhysics.DEFAULT_EXCITED
        alpha = PolarizabilityExplorer.polarizabilities(COOLING_VECTOR_TENSOR_MODEL,lambda*1e9)
        excited_manifold = OOTPhysics.Manifold(;alpha_v=alpha.vector,template.gF,template.F,template.mF,
                                               axis=OOTPhysics.to_cooling_frame(template.axis))
        available_tensor = alpha.tensor
        tensor_value = tensor_enabled ? alpha.tensor : 0.0
    end

    beams = if isnothing(lasers)
        combined ? gradient_helicity_lasers(
                OpticalTrap(trap_pairs,excited_manifold,nothing,tensor_value,available_tensor,0.,0.,
                            CombinedResponses(pair_responses,displaced)),
                detuning,beam_intensity,beam_waist) :
        transverse ? transverse_lasers(trap_pairs,pair_responses,detuning,beam_intensity,beam_waist) :
                     default_lasers(detuning, beam_intensity, beam_waist; optical_trap)
    else
        supplied = Tuple(lasers)
        !isempty(supplied) && all(laser -> laser isa LaserParams, supplied) ||
            throw(ArgumentError("lasers must contain one or more complete LaserParams pairs"))
        directions = [(laser.axis, laser.direction) for laser in supplied]
        allunique(directions) && all(((axis, sign),) -> (axis, -sign) in directions, directions) ||
            throw(ArgumentError("each supplied axis must have one beam in each direction"))
        supplied
    end

    g=gravity isa Tuple ? gravity : transverse ? OOTPhysics.to_cooling_frame((gravity,0.,0.)) : (gravity,0.,0.)
    beams=vertical_cooling_lasers(beams,g,vertical_cooling_imbalance)

    conservative_force in (:off, :ground, :excited, :occupied) ||
        throw(ArgumentError("conservative_force must be :off, :ground, :excited, or :occupied"))
    optical_trap || conservative_force === :off ||
        throw(ArgumentError("conservative_force requires optical_trap=true"))
    if optical_trap && !transverse
        trap_pairs, excited_manifold, tensor_value, available_tensor =
            auxiliary_setup(auxiliary_pairs,auxiliary_wavelength,auxiliary_half_angle,
                            excited_manifold,tensor_polarizability,tensor_enabled)
    elseif !optical_trap
        tensor_value = something(tensor_polarizability,0.0)
        tensor_enabled && throw(ArgumentError("tensor_enabled requires optical_trap=true"))
    end
    isfinite(tensor_value) || throw(ArgumentError("tensor_polarizability must be finite"))
    if !iszero(tensor_value) && (!optical_trap || excited_manifold.F != 1.5)
        throw(ArgumentError("tensor scattering requires optical_trap=true and excited F=3/2"))
    end
    pumping_basis in (:local,:fixed_x) || throw(ArgumentError("pumping_basis must be :local or :fixed_x"))
    scalar_values = Float64.((ground_scalar_polarizability,excited_scalar_polarizability))
    all(isfinite,scalar_values) || throw(ArgumentError("scalar polarizabilities must be finite"))
    if !all(iszero,scalar_values) && !(optical_pumping && optical_trap && pumping_basis === :local)
        throw(ArgumentError("scalar polarizability requires local optical pumping with the trap enabled"))
    end
    if !(optical_pumping && pumping_basis===:local) &&
       any(l->l.propagation_axis!=ntuple(i->Float64(i==l.axis),3),beams)
        throw(ArgumentError("rotated cooling beams require local optical pumping"))
    end
    if optical_pumping
        pumping_basis === :fixed_x && !iszero(tensor_value) &&
            throw(ArgumentError("the legacy fixed-x comparison cannot include tensor scattering"))
        conservative_force in (:off,:occupied) ||
            throw(ArgumentError("use Occupied state for the conservative force with optical pumping"))
        (!optical_trap || excited_manifold.F == 1.5) ||
            throw(ArgumentError("optical pumping requires excited F=3/2"))
    elseif conservative_force === :occupied
        throw(ArgumentError("occupied-state force requires optical_pumping=true"))
    end
    trap = if optical_trap
        manifold = conservative_force === :ground ? OOTPhysics.DEFAULT_GROUND :
                   conservative_force === :excited ? excited_manifold : nothing
        responses=combined ? CombinedResponses(pair_responses,displaced) : pair_responses
        OpticalTrap(trap_pairs, excited_manifold, manifold, tensor_value, available_tensor, scalar_values..., responses)
    else
        isnothing(auxiliary_pairs) || throw(ArgumentError("auxiliary_pairs requires optical_trap=true"))
        nothing
    end
    pumping = if !optical_pumping
        nothing
    elseif pumping_basis === :local
        LocalPumping(beams;transverse)
    else
        OpticalPumping.PumpModel(map(pumping_bound_beam,beams); stimulated_emission)
    end
    if (auxiliary_scattering_loss || auxiliary_photon_scattering) && (isnothing(trap) || !(pumping isa LocalPumping))
        throw(ArgumentError("auxiliary scattering loss requires the trap and local optical pumping"))
    end
    auxiliary_loss = (auxiliary_scattering_loss || auxiliary_photon_scattering) ? auxiliary_loss_model() : nothing
    (metastable_repumping || clock_repumping) && isnothing(auxiliary_loss) &&
        throw(ArgumentError("metastable repumping requires auxiliary scattering loss and local optical pumping"))
    repumper = if metastable_repumping || clock_repumping
        RepumpModel(metastable_repumping ? something(repump_beam,default_repump_beam(gravity,transverse)) : nothing,
                    clock_repumping ? something(clock_repump_beam,default_repump_beam(gravity,transverse;
                        linewidth=CLOCK_REPUMP_LINEWIDTH,upper_hfs=CLOCK_REPUMP_UPPER_HFS)) : nothing;transverse)
    else
        nothing
    end
    waist_limit = if auxiliary_waist_cutoff && !isnothing(trap)
        minimum(pair -> minimum(auxiliary_beam(pair).waists), trap.pairs; init=Inf)
    else
        Inf
    end
    return OOTConfig(beams,something(geometry,:longitudinal), Int(atom_count), Float64(mass), Float64(initial_temperature),
                     Float64(initial_spread), Float64(time_step), Int(total_steps),
                     Int(record_interval), Float64(escape_distance), waist_limit, gravity isa Real ? Float64(gravity) : map(Float64,gravity), trap,
                     pumping, conservative_force === :occupied, stimulated_emission, auxiliary_loss, auxiliary_photon_scattering, repumper)
end

function emission_direction(rng, projection)
    azimuth_sin, azimuth_cos = sincos(2π * rand(rng))
    transverse = sqrt(1 - projection^2)
    return (projection, transverse * azimuth_cos, transverse * azimuth_sin)
end

trap_field(position, ::Nothing) = (0.0, 0.0, 0.0)

function trap_observables(position,trap)
    ground = OOTPhysics.DEFAULT_GROUND
    if !isnothing(trap.pair_responses)
        ground = OOTPhysics.Manifold(;ground.alpha_v,ground.gF,ground.F,ground.mF,
                                     axis=OOTPhysics.to_cooling_frame(ground.axis))
    end
    return OOTPhysics.evaluate(trap.pairs,ground,trap.excited,position...;
                               pair_responses=angled_responses(trap.pair_responses))
end

trap_field(position,trap) = trap_observables(position,trap).excited.field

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

laser_direction(laser) = laser.direction .* laser.propagation_axis
function beam_envelope(laser,position)
    offset = position .- laser.center
    transverse = offset .- dot(laser.propagation_axis,offset).*laser.propagation_axis
    return OOTPhysics.cooling_envelope(sum(abs2,transverse),laser.waist)
end

function trap_saturation(laser, velocity, field, trap, position)
    k = 2π * laser.frequency / C0
    helicity = laser.polarization === RIGHT_CIRCULAR ? 1 : -1
    projection = zeeman_projection(field, trap, laser.axis)
    delta = 2π * (laser.frequency - resonance) -
            k * laser.direction * velocity[laser.axis] - helicity * projection
    return OOTPhysics.detuned_saturation(delta, laser.intensity * beam_envelope(laser,position) / cooling_saturation_intensity, decay_rate)
end

function trap_scattering_rates(beams, velocity, field, trap, position=(0.,0.,0.))
    weights = map(laser -> trap_saturation(laser, velocity, field, trap, position), beams)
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

function tensor_scattering_rates(beams, velocity, spectrum, position=(0.,0.,0.))
    weights = map(beams) do laser
        line = spectrum[laser.axis]
        helicity = laser.polarization === RIGHT_CIRCULAR ? 2 : 1
        delta = 2π * (laser.frequency - resonance) -
                (2π * laser.frequency / C0) * laser.direction * velocity[laser.axis]
        s = laser.intensity * beam_envelope(laser,position) / cooling_saturation_intensity
        sum(line.weights[helicity] .* map(shift ->
            OOTPhysics.detuned_saturation(delta-shift,s,decay_rate), line.shifts))
    end
    return OOTPhysics.scattering_scale(sum(weights), decay_rate) .* weights
end

# Thin a Poisson process bounded by each beam's isolated on-resonance rate.
# Evaluate Doppler shifts at each event. Hold dressed spectra fixed within a time step.
function trap_step(position, momentum, config, rng)
    remaining = config.time_step
    gravity = (config.mass .* gravity_vector(config))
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
                trap_scattering_rates(beams, velocity, trap_field(position, config.trap), config.trap, position) :
                tensor_scattering_rates(beams, velocity, spectrum, position)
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

const PUMP_MF = (-0.5,0.5,-1.5,-0.5,0.5,1.5)

function pumping_bound_beam(laser)
    # Helicity labels use the positive Cartesian beam axis, as in the
    # effective scattering path. Resolve transverse circular light in x.
    polarization = if laser.axis != 1
        (0.25,0.5,0.25)
    elseif laser.polarization === RIGHT_CIRCULAR
        (0.0,0.0,1.0)
    else
        (1.0,0.0,0.0)
    end
    return OpticalPumping.PumpBeam(; saturation=laser.intensity/cooling_saturation_intensity,
                                    polarization)
end

function occupied_force(position, state, config)
    gravity = (config.mass .* gravity_vector(config))
    config.occupied_force || return gravity
    ground = state in (OpticalPumping.G_MINUS,OpticalPumping.G_PLUS)
    level = ground ? OOTPhysics.DEFAULT_GROUND : config.trap.excited
    iszero(level.alpha_v) && return gravity
    sample = OOTPhysics.evaluate(config.trap.pairs, OOTPhysics.DEFAULT_GROUND,
                                 config.trap.excited, position...)
    field = ground ? sample.ground : sample.excited
    scale = -level.gF*OOTPhysics.MU_B*PUMP_MF[Int(state)+1]
    return gravity .+ scale .* (field.field_gradx[1],field.field_grady[1],field.field_gradz[1])
end

function pumping_acceptance(event, state, position, momentum, config)
    event.beam == 0 && return 1.0
    laser = config.molasses_lasers[event.beam]
    delta = 2π * (laser.frequency-resonance) -
            (2π*laser.frequency/C0)*laser.direction*momentum[laser.axis]/config.mass
    if !isnothing(config.trap)
        sample = OOTPhysics.evaluate(config.trap.pairs, OOTPhysics.DEFAULT_GROUND,
                                     config.trap.excited, position...)
        g,e = event.kind === :absorption ? (state,event.destination) : (event.destination,state)
        ground = OOTPhysics.DEFAULT_GROUND
        excited = config.trap.excited
        delta -= OOTPhysics.MU_B/OOTPhysics.HBAR *
                 (excited.gF*PUMP_MF[Int(e)+1]*sample.excited.field[1] -
                  ground.gF*PUMP_MF[Int(g)+1]*sample.ground.field[1])
    end
    return beam_envelope(laser,position) / (1 + (2delta/OpticalPumping.GAMMA)^2)
end

function pumping_step(position, momentum, state, config, rng, counts=nothing)
    remaining = config.time_step
    force = occupied_force(position,state,config)
    while remaining > 0
        event = OpticalPumping.sample_transition(rng,config.pumping,state)
        wait = isnothing(event) ? Inf : event.wait
        dt = min(wait,remaining)
        position = map((x,p,f)->x+(p+f*dt/2)*dt/config.mass,position,momentum,force)
        next_force = occupied_force(position,state,config)
        momentum = map((p,f,n)->p+(f+n)*dt/2,momentum,force,next_force)
        force = next_force
        remaining -= dt
        wait > dt && break
        if event.beam == 0
            isnothing(counts) || (counts[1] += 1)
            direction = emission_direction(rng,2rand(rng)-1)
            momentum = map((p,u)->p-HPLANCK/molasses_wavelength*u,momentum,direction)
        else
            rand(rng) < pumping_acceptance(event,state,position,momentum,config) || continue
            isnothing(counts) || event.kind !== :stimulated || (counts[2] += 1)
            laser = config.molasses_lasers[event.beam]
            sign = event.kind === :absorption ? 1 : -1
            recoil = sign * HPLANCK*laser.frequency/C0*laser.direction
            momentum = Base.setindex(momentum,momentum[laser.axis]+recoil,laser.axis)
        end
        state = event.destination
        force = occupied_force(position,state,config)
    end
    return position,momentum,Int(state)+1
end

include("OOTLocalPumping.jl")
include("OOTTransverse.jl")
include("OOTCombined.jl")
include("OOTAuxiliaryLoss.jl")
include("OOTRepumping.jl")

const METASTABLE_P2 = 7
const METASTABLE_P0 = 11
dark_state_code(level) = level.manifold===:P0 ? METASTABLE_P0 : METASTABLE_P2

function pumping_stationary(config,position,velocity)
    config.pumping isa LocalPumping && return dressed_stationary(config,position,velocity)
    model = config.pumping
    generator = zeros(6,6)
    state_forces = zeros(3,6)
    emissions = zeros(2,6)
    for state in OpticalPumping.LEVELS
        i = Int(state)+1
        for event in OpticalPumping.transition_rates(model,state)
            rate = event.rate*pumping_acceptance(event,state,position,config.mass .* velocity,config)
            generator[Int(event.destination)+1,i] += rate
            generator[i,i] -= rate
            if event.beam == 0
                emissions[1,i] += rate
            else
                laser = config.molasses_lasers[event.beam]
                stimulated = event.kind === :stimulated
                emissions[2,i] += stimulated*rate
                state_forces[laser.axis,i] += (stimulated ? -1 : 1) *
                    HPLANCK*laser.frequency/C0*laser.direction*rate
            end
        end
    end
    generator ./= max(norm(generator,Inf),1.)
    right,left = nullspace(generator),nullspace(generator')
    initial = [0.5,0.5,0.,0.,0.,0.]
    population = right*((left'*right) \ (left'*initial))
    spontaneous,stimulated = emissions*population
    return (; force=Tuple(state_forces*population),spontaneous,stimulated)
end

function step(position, momentum, state, config, rng)
    state == METASTABLE_P2 && return position,momentum,state
    if config.pumping isa LocalPumping
        p,m,psi,_,_,_,hazard,_ = local_pumping_step(position,momentum,lab_spinor(state),config,rng)
        lost = hazard > 0 && rand(rng) < auxiliary_loss_probability(hazard)
        return p,m,lost ? METASTABLE_P2 : argmax(spin_populations(psi))
    elseif !isnothing(config.pumping)
        return pumping_step(position,momentum,OpticalPumping.Level(state-1),config,rng)
    end
    position, momentum = trap_step(position, momentum, config, rng)
    return position, momentum, 0
end

function local_mean_force(velocity::NTuple{3,Real}, config; position=(0.0, 0.0, 0.0))
    if !isnothing(config.pumping)
        stationary = pumping_stationary(config,position,velocity)
        force = stationary.force .+ (config.mass .* gravity_vector(config))
        if config.occupied_force && config.pumping isa LocalPumping
            derivatives = stark_derivatives(position,config.trap)
            force = force .+ map(derivative -> -OOTPhysics.HBAR *
                sum(real(tr(ρ*d)) for (ρ,d) in zip(stationary.densities,derivative)),derivatives)
        end
        return force
    end
    force = collect(config.mass .* gravity_vector(config))
    if has_conservative_force(config.trap)
        force .+= vector_stark_force(position, config.trap)
    end
    rates = has_tensor(config.trap) ?
            tensor_scattering_rates(config.molasses_lasers, velocity, tensor_spectrum(position, config.trap), position) :
            trap_scattering_rates(config.molasses_lasers, velocity, trap_field(position, config.trap), config.trap, position)
    for (laser, rate) in zip(config.molasses_lasers, rates)
        recoil = HPLANCK * laser.frequency / C0 * laser.direction
        force[laser.axis] += recoil * rate
    end
    return Tuple(force)
end

"""Return stationary force, full damping (kg/s), position Jacobian (N/m),
and mechanical eigenvalues with the internal state in local steady state.
"""
function local_force_coefficients(config; position=(0.0,0.0,0.0), dv=1e-4, dx=1e-7)
    isfinite(dv) && dv > 0 || throw(ArgumentError("dv must be finite and positive"))
    isfinite(dx) && dx > 0 || throw(ArgumentError("dx must be finite and positive"))
    rest = (0.0, 0.0, 0.0)
    force = local_mean_force(rest, config; position)
    damping = hcat(map(1:3) do axis
        velocity = dv .* LAB_AXES[axis]
        -collect(local_mean_force(velocity,config;position) .-
                 local_mean_force(map(-,velocity),config;position))/(2dv)
    end...)
    beta = Tuple(diag(damping))
    jacobian = zeros(3,3)
    if !isnothing(config.trap)
        for axis in 1:3
            offset = ntuple(i -> i == axis ? dx : 0.0, 3)
            positive = local_mean_force(rest, config; position=position .+ offset)
            negative = local_mean_force(rest, config; position=position .- offset)
            jacobian[:,axis] .= (positive .- negative) ./ (2dx)
        end
    end
    dynamics = [zeros(3,3) Matrix{Float64}(I,3,3); jacobian/config.mass -damping/config.mass]
    return (; force, beta, position_jacobian=jacobian, damping, eigenvalues=eigvals(dynamics))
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
            mean_position=ntuple(i -> mean(p -> p[i], positions), 3),
            median_absolute_position=median(abs(p[1]) for p in positions),
            average_speed=mean(speeds),
            rms_speed=sqrt(mean(abs2, speeds)),
            temperature_xyz=temperature_xyz,
            kinetic_temperature=mean(temperature_xyz))
end

cell_coordinates(position,config) = config.geometry in (:transverse,:combined) ?
    OOTPhysics.to_grating_frame(position) : position

well_half_width(config) = isnothing(config.trap) ? Inf :
    minimum(p->auxiliary_beam(p).wavelength/(4sin(auxiliary_beam(p).half_angle)),config.trap.pairs)

outside_escape_bounds(position, config) =
    maximum(abs,cell_coordinates(position,config)) > config.escape_half_width || norm(position) > config.escape_distance

"""
    simulate(config=initialize_oot(); rng=Random.default_rng(), initial_positions=nothing, yield_interval=0, progress=nothing, trap_schedule=nothing)

Run a fresh cloud and return histories grouped by atom, final phase-space data,
escape flags, and cloud statistics. Each atom has its own recorded times.
Positions and momenta are (x, y, z) tuples, in m and kg·m/s.
The three-dimensional kinetic temperature is the mean of the three axis temperatures. Internal
state histories use 1-based indices into `OpticalPumping.LEVELS` when pumping is
enabled and zeros in effective scattering mode. In the local coherent model,
indices are the dominant internal-basis component for display only. Transverse
spinors retain the original grating-frame magnetic basis. Spatial inputs and
outputs use the Cartesian cooling frame. Use
`population_history` for the probabilities and `spinors` for the final states.
`emission_counts` has spontaneous and stimulated rows, one column per atom,
when either optical-pumping mode is enabled. State index 7 denotes terminal
³P₂ shelving. State indices 8 and 9 denote the repump ³D₂ and ³P₁ F=1/2
cascade levels. Index 10 denotes decay through an unmodeled branch. When
repumping is enabled, `repump_states` and `repump_state_history` preserve F and
mF outside the 556 nm cycle. `loss_times` is Inf for atoms without permanent loss,
and `excited_dwell` records cumulative ³P₁ residence in local pumping.
Pass a seeded RNG for reproducible runs. Supply one finite (x, y, z) position
per atom via `initial_positions` to override the initial Gaussian cloud. A positive
`yield_interval` lets other tasks run after that many time steps. Set
`parallel=true` to partition atoms across Julia threads with independent RNG
streams; the stream partition depends on the thread count.
An optional `progress(completed, total)` callback receives timestep counts.
If every atom exits early, the final count is the last simulated step.
`trap_schedule` optionally supplies one `(trap, center)` sample per mechanical
timestep, with optional `lasers` and an optional final sample for the run endpoint. Optical fields
are held fixed within each step. Containment follows the moving center.
Set `remove_shelved=true` to end trajectories at the first resolved entry into a dark
³P₀ or ³P₂ manifold that has no repumper.
"""
function simulate(config=initialize_oot(); rng::AbstractRNG=Random.default_rng(),
                  initial_positions=nothing, yield_interval::Integer=0, parallel::Bool=false,
                  progress=nothing, trap_schedule=nothing, remove_shelved::Bool=false)
    if parallel && Threads.nthreads()>1 && config.atom_count>1
        return simulate_batches(config,rng,initial_positions,yield_interval,progress,trap_schedule,remove_shelved)
    end
    isnothing(trap_schedule) || length(trap_schedule) in (config.total_steps,config.total_steps+1) ||
        throw(ArgumentError("trap_schedule needs one sample per step and may include the endpoint"))
    atoms = 1:config.atom_count
    positions = if isnothing(initial_positions) && config.geometry in (:transverse,:combined)
        OOTPhysics.to_cooling_frame.(central_load_positions(rng,config.atom_count,0.7*well_half_width(config)))
    elseif isnothing(initial_positions)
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
    config.geometry in (:transverse,:combined) && (momenta = OOTPhysics.to_cooling_frame.(momenta))
    states = isnothing(config.pumping) ? zeros(Int,config.atom_count) : rand(rng,1:2,config.atom_count)
    local_states = config.pumping isa LocalPumping
    spinors = local_states ? lab_spinor.(states) : nothing
    emission_counts = isnothing(config.pumping) ? nothing : zeros(Int,2,config.atom_count)
    absorption_counts = local_states ? zeros(Int,config.atom_count) : nothing
    population_history = local_states ? [[spin_populations(psi)] for psi in spinors] : nothing
    escaped = BitVector([outside_escape_bounds(position,config) for position in positions])
    lost = falses(config.atom_count)
    loss_times = fill(Inf,config.atom_count)
    auxiliary_loss_hazard = zeros(config.atom_count)
    repump_states = Union{Nothing,RepumpLevel}[nothing for _ in atoms]
    repump_state_history = [Union{Nothing,RepumpLevel}[state] for state in repump_states]
    shelving_times = [Float64[] for _ in atoms]
    repumping_times = [Float64[] for _ in atoms]
    repumping_delays = [Float64[] for _ in atoms]
    auxiliary_photon_stats = [AuxiliaryPhotonStats() for _ in atoms]
    excited_dwell = zeros(config.atom_count)
    active_steps = zeros(Int,config.atom_count)
    half_width = well_half_width(config)
    site = isnothing(trap_schedule) || isempty(trap_schedule) ? (0.,0.,0.) : first(trap_schedule).center
    sustained_containment = BitVector([maximum(abs,cell_coordinates(p.-site,config))<=half_width for p in positions])
    first_site_exit = ifelse.(sustained_containment,Inf,0.)
    initial = cloud_summary(positions, momenta, config.mass)
    trajectories = [[position] for position in positions]
    momentum_history = [[momentum] for momentum in momenta]
    state_history = [[state] for state in states]
    times = [[0.0] for _ in atoms]

    steps_completed = 0
    isnothing(progress) || progress(0,config.total_steps)
    for i in 1:config.total_steps
        all(escaped .| lost) && break
        step_config = if isnothing(trap_schedule)
            config
        else
            sample = trap_schedule[i]
            site = sample.center
            hasproperty(sample,:lasers) ? with_lasers(with_trap(config,sample.trap),sample.lasers) :
                with_trap(config,sample.trap)
        end
        if !isnothing(trap_schedule) && i<length(trap_schedule)
            site = trap_schedule[i+1].center
        end
        for j in atoms
            (escaped[j] || lost[j]) && continue
            active_steps[j] += 1
            if local_states
                p,m = positions[j],momenta[j]
                start_position = p
                remaining = config.time_step
                while remaining > 0 && !lost[j]
                    if !isnothing(repump_states[j])
                        start_level = repump_states[j]
                        stats = config.auxiliary_photon_scattering ? auxiliary_photon_stats[j] : nothing
                        p,m,level,remaining = if isnothing(config.repumper)
                            auxiliary_dark_step(p,m,start_level,step_config,rng,stats;duration=remaining)
                        else
                            repump_step(p,m,start_level,step_config,rng;stats,duration=remaining)
                        end
                        repump_states[j] = level
                        if remove_shelved && level.manifold in DARK_MANIFOLDS && !repumps(config.repumper,level.manifold)
                            lost[j] = true
                            loss_times[j] = i*config.time_step-remaining
                            states[j] = dark_state_code(level)
                        elseif level.manifold === :lost
                            lost[j] = true
                            loss_times[j] = i*config.time_step-remaining
                            states[j] = 10
                        elseif level.manifold === :ground || (level.manifold === :P1 && level.two_f==3)
                            time = i*config.time_step-remaining
                            if length(shelving_times[j])>length(repumping_times[j])
                                push!(repumping_times[j],time)
                                push!(repumping_delays[j],time-last(shelving_times[j]))
                            end
                            state = level.manifold === :ground ? 1+((level.two_m+1)÷2) : 3+((level.two_m+3)÷2)
                            spinors[j] = lab_spinor(state)
                            states[j] = state
                            repump_states[j] = nothing
                        else
                            states[j] = level.manifold in DARK_MANIFOLDS ? dark_state_code(level) :
                                        level.manifold in (:D1,:D2) ? 8 : 9
                        end
                    end
                    if remaining > 0 && !lost[j] && isnothing(repump_states[j])
                        start_position = p
                        was_excited = length(spinors[j])==4
                        stats = config.auxiliary_photon_scattering ? auxiliary_photon_stats[j] : nothing
                        p,m,spinors[j],spontaneous,stimulated,dwell,hazard,density,dark =
                            local_pumping_step(p,m,spinors[j],step_config,rng; duration=remaining,stats)
                        absorption_counts[j] += spontaneous+stimulated+(length(spinors[j])==4 || !isnothing(dark))-was_excited
                        emission_counts[1,j] += spontaneous
                        emission_counts[2,j] += stimulated
                        excited_dwell[j] += dwell
                        auxiliary_loss_hazard[j] += hazard
                        if !isnothing(dark)
                            level,unspent = dark
                            repump_states[j] = level
                            states[j] = level.manifold in DARK_MANIFOLDS ? dark_state_code(level) : 9
                            if level.manifold in DARK_MANIFOLDS
                                time = i*config.time_step-unspent
                                push!(shelving_times[j],time)
                                if remove_shelved && !repumps(config.repumper,level.manifold)
                                    lost[j] = true
                                    loss_times[j] = time
                                end
                            end
                            remaining = unspent
                            continue
                        elseif hazard > 0 && rand(rng) < auxiliary_loss_probability(hazard)
                            push!(shelving_times[j], i*config.time_step)
                            spinors[j] = ComplexF64[]
                            level = shelved_level(step_config,start_position,density,rng)
                            states[j] = dark_state_code(level)
                            if repumps(config.repumper,level.manifold)
                                repump_states[j] = level
                            else
                                lost[j] = true
                                loss_times[j] = i*config.time_step
                            end
                        else
                            states[j] = argmax(spin_populations(spinors[j]))
                        end
                    end
                    remaining = 0.
                end
                positions[j],momenta[j] = p,m
            elseif !isnothing(config.pumping)
                positions[j],momenta[j],states[j] = pumping_step(positions[j],momenta[j],
                    OpticalPumping.Level(states[j]-1),step_config,rng,view(emission_counts,:,j))
            else
                positions[j],momenta[j],states[j] = step(positions[j],momenta[j],states[j],step_config,rng)
            end
            inside = maximum(abs,cell_coordinates(positions[j].-site,config))<=half_width
            if sustained_containment[j] && !inside && !lost[j]
                first_site_exit[j] = i*config.time_step
            end
            sustained_containment[j] &= inside
            escaped[j] = !lost[j] && outside_escape_bounds(positions[j],config)
            if i % config.record_interval == 0 || escaped[j] || lost[j] || i == config.total_steps
                push!(times[j], i * config.time_step)
                push!(trajectories[j], positions[j])
                push!(momentum_history[j], momenta[j])
                push!(state_history[j], states[j])
                if local_states
                    push!(population_history[j], states[j] > 6 ? ntuple(_->0.0,6) : spin_populations(spinors[j]))
                    push!(repump_state_history[j],repump_states[j])
                end
            end
        end
        steps_completed = i
        if i % 100 == 0
            isnothing(progress) || progress(i,config.total_steps)
        end
        if yield_interval > 0 && i % yield_interval == 0
            yield()
        end
    end
    isnothing(progress) || progress(steps_completed,config.total_steps)

    final = cloud_summary(positions, momenta, config.mass)
    return (; config, times, trajectories, momentum_history, state_history,
            positions, momenta, states, escaped, lost, loss_times, auxiliary_loss_hazard, auxiliary_photon_stats, excited_dwell,
            shelving_times, repumping_times, repumping_delays, repump_states, repump_state_history,
            initial, final, spinors, population_history, emission_counts, absorption_counts, active_steps,
            first_site_exit,sustained_containment=sustained_containment .& .!escaped .& .!lost,
            endpoint_containment=BitVector([maximum(abs,cell_coordinates(p.-site,config))<=half_width for p in positions]) .& .!escaped .& .!lost,
            steps_completed, duration=config.total_steps * config.time_step,
            retained_fraction=count(!, escaped .| lost) / config.atom_count)
end

function with_trap(config,trap)
    fields = ntuple(i->fieldname(typeof(config),i)===:trap ? trap : getfield(config,i),
                    fieldcount(typeof(config)))
    return OOTConfig(fields...)
end

function with_lasers(config,lasers)
    pumping = config.pumping isa LocalPumping ?
        LocalPumping(lasers;transverse=config.geometry in (:transverse,:combined)) : config.pumping
    fields = ntuple(fieldcount(typeof(config))) do i
        name = fieldname(typeof(config),i)
        name === :molasses_lasers && return lasers
        name === :pumping && return pumping
        return getfield(config,i)
    end
    return OOTConfig(fields...)
end

# The atoms are independent. Partitioning by atom avoids a scheduling barrier
# at every timestep and keeps each batch on a private random stream.
function simulate_batches(config,rng,initial_positions,yield_interval,progress,trap_schedule,remove_shelved)
    n = config.atom_count
    batches = min(n,Threads.nthreads())
    atom_ranges = [((i-1)*n÷batches+1):(i*n÷batches) for i in 1:batches]
    positions = isnothing(initial_positions) ? nothing : collect(initial_positions)
    isnothing(positions) || length(positions)==n ||
        throw(ArgumentError("initial_positions must contain one position per atom"))
    seeds = rand(rng,UInt64,batches)
    results = Vector{NamedTuple}(undef,batches)
    steps = [Threads.Atomic{Int}(0) for _ in 1:batches]
    finished = [Threads.Atomic{Bool}(false) for _ in 1:batches]
    polling = Ref(true)
    monitor = if !isnothing(progress)
        progress(0,config.total_steps)
        @async while polling[]
            active = [steps[i][] for i in eachindex(steps) if !finished[i][]]
            isempty(active) || progress(minimum(active),config.total_steps)
            sleep(0.1)
        end
    end
    try
        Threads.@threads for i in eachindex(atom_ranges)
            indices = atom_ranges[i]
            batch_fields = ntuple(j->fieldname(typeof(config),j)===:atom_count ? length(indices) : getfield(config,j),
                                  fieldcount(typeof(config)))
            batch = OOTConfig(batch_fields...)
            batch_positions = isnothing(positions) ? nothing : positions[indices]
            callback = isnothing(progress) ? nothing : (completed,_) -> (steps[i][] = completed)
            results[i] = simulate(batch;rng=Random.Xoshiro(seeds[i]),initial_positions=batch_positions,
                                  yield_interval,progress=callback,trap_schedule,remove_shelved)
            finished[i][] = true
        end
    finally
        polling[] = false
        isnothing(monitor) || wait(monitor)
    end
    steps_completed = maximum(r->r.steps_completed,results)
    isnothing(progress) || progress(steps_completed,config.total_steps)
    # All non-summary fields are grouped by atom, including optional histories
    # and the event-count matrix with one column per atom.
    keys_to_merge = filter(k->k ∉ (:config,:initial,:final,:duration,:retained_fraction,:steps_completed),keys(first(results)))
    fields = map(keys_to_merge) do key
        parts = map(r->r[key],results)
        isnothing(first(parts)) ? nothing : key===:emission_counts ? reduce(hcat,parts) : reduce(vcat,parts)
    end
    cloud = NamedTuple{keys_to_merge}(fields)
    initial = cloud_summary(first.(cloud.trajectories),first.(cloud.momentum_history),config.mass)
    final = cloud_summary(cloud.positions,cloud.momenta,config.mass)
    return (;config,initial,final,cloud...,steps_completed,duration=config.total_steps*config.time_step,
            retained_fraction=count(!,cloud.escaped .| cloud.lost)/n)
end

function containment_summary(result)
    sustained = findall(result.sustained_containment)
    endpoint = findall(result.endpoint_containment)
    n = result.config.atom_count
    summary(indices) = isempty(indices) ? nothing :
        cloud_summary(result.positions[indices],result.momenta[indices],result.config.mass)
    exposure = sum(result.active_steps)*result.config.time_step
    counts = isnothing(result.emission_counts) ? nothing : sum(result.emission_counts;dims=2)
    return (; n, sustained=length(sustained), endpoint=length(endpoint),
            sustained_cloud=summary(sustained),endpoint_cloud=summary(endpoint),whole_cloud=result.final,
            excited_fraction=exposure>0 ? sum(result.excited_dwell)/exposure : NaN,
            absorption_rate=exposure==0 || isnothing(counts) ? NaN :
                (hasproperty(result,:absorption_counts) && !isnothing(result.absorption_counts) ?
                 sum(result.absorption_counts) : sum(counts)+count(>(2),result.states))/exposure,
            stimulated_rate=isnothing(counts) || exposure==0 ? NaN : counts[2]/exposure,
            spontaneous_rate=isnothing(counts) || exposure==0 ? NaN : counts[1]/exposure)
end

"""Summarize central and neighboring stable cells and principal-axis cloud statistics."""
function transverse_confinement(result,stable_positions,axes;neighbor_hold=0.05)
    config = result.config
    periods = ntuple(3) do axis
        p = only(filter(p->OOTPhysics.grating_index(p)==axis,config.trap.pairs))
        p.beam.wavelength/(2sin(p.beam.half_angle))
    end
    cell(position) = ntuple(i->round(Int,cell_coordinates(position,config)[i]/periods[i]),3)
    sites = Dict(cell(position)=>position for position in stable_positions)
    neighbors = Set(filter(c->c!=(0,0,0),collect(keys(sites))))
    retained = findall(.!result.escaped .& .!result.lost)
    central_end = findall(result.endpoint_containment)
    neighbor_end = filter(i->cell(result.positions[i]) in neighbors,retained)
    neighbor_sustained = filter(neighbor_end) do i
        target = cell(result.positions[i])
        first_frame = max(1,searchsortedlast(result.times[i],result.duration-neighbor_hold))
        all(p->cell(p)==target,@view(result.trajectories[i][first_frame:end]))
    end
    visited = count(path->any(p->cell(p) in neighbors,path),result.trajectories)
    function principal(positions,momenta)
        isempty(positions) && return nothing
        rms = ntuple(3) do i
            sqrt(mean(p->abs2(dot(view(axes,:,i),p)),positions))
        end
        temperature = ntuple(3) do i
            velocity = [dot(view(axes,:,i),p)/config.mass for p in momenta]
            length(velocity)>1 ? config.mass/k_B*var(velocity;corrected=false) : NaN
        end
        return (;temperature,rms,n=length(positions))
    end
    return (;central_sustained=count(result.sustained_containment),central_endpoint=count(result.endpoint_containment),
            neighbor_endpoint=length(neighbor_end),neighbor_sustained=length(neighbor_sustained),
            neighbor_visited=visited,escaped=count(result.escaped),n=config.atom_count,
            initial=principal(first.(result.trajectories),first.(result.momentum_history)),
            central_cloud=principal(result.positions[central_end],result.momenta[central_end]),
            neighbor_cloud=principal([result.positions[i].-sites[cell(result.positions[i])] for i in neighbor_end],
                                     result.momenta[neighbor_end]),
            last_states=principal(result.positions,result.momenta))
end

function report_containment(result)
    s = containment_summary(result)
    @printf("Central containment: sustained %d/%d · endpoint %d/%d\n",s.sustained,s.n,s.endpoint,s.n)
    for (label,cloud) in (("Sustained",s.sustained_cloud),("Endpoint",s.endpoint_cloud))
        isnothing(cloud) && continue
        @printf("%s: T %.3g µK · RMS radius %.3g µm\n",label,
                1e6cloud.kinetic_temperature,1e6cloud.rms_position)
    end
    if s.endpoint==0
        @printf("Last recorded states: T %.3g µK · RMS radius %.3g µm\n",
                1e6s.whole_cloud.kinetic_temperature,1e6s.whole_cloud.rms_position)
    end
    @printf("Excited: %.3g%% · absorption %.3g/s · stimulated %.3g/s · spontaneous %.3g/s per active atom\n",
            100s.excited_fraction,s.absorption_rate,s.stimulated_rate,s.spontaneous_rate)
    return s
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

# Express the full 3D trajectory in the transverse grating basis.
function grating_coordinates(position)
    x,y,z = OOTPhysics.to_grating_frame(position)
    return (x,(y+z)/sqrt(2),(z-y)/sqrt(2))
end

function update_trajectory_plot!(plot, result)
    (; paths, endpoints, endpoint_markers, axis, grating) = plot
    coordinates = grating ? grating_coordinates : identity
    for (i, trajectory) in enumerate(result.trajectories)
        points = [Point3f((1e6 .* coordinates(p))...) for p in trajectory]
        paths[i][] = points
        endpoint_markers[i][] = result.lost[i] ? :diamond : :circle
        endpoints[i][] = points[end:end]
    end
    radii = ntuple(i -> max(1.0, 1.05 * maximum(abs(p[i]) for path in paths for p in path[])), 3)
    limits!(axis, map(r -> (-r,r),radii)...)
end

function trajectory_axis(layout, count; positions_only=Observable(false), replaying=Observable(false),
                         grating=false, cooling_frame=false)
    labels = grating ? ("u · grating 1 (µm)", "v · gratings (2 + 3)/√2 (µm)", "w · gratings (3 − 2)/√2 (µm)") :
             cooling_frame ? ("x · cooling axis 1 (µm)", "y · cooling axis 2 (µm)", "z · cooling axis 3 (µm)") :
                             ("x (µm)", "y (µm)", "z (µm)")
    axis = Axis3(layout; xlabel=labels[1], ylabel=labels[2], zlabel=labels[3],
                 title="$count atom trajectories", aspect=:data, zoommode=:center)
    # Re-anchor the 3D view to the central site on scroll.
    scroll_zoom = Makie.ScrollZoom(0.05, NaN)
    deregister_interaction!(axis, :scrollzoom)
    register_interaction!(axis, :trap_center_zoom) do event, ax
        event isa Makie.ScrollEvent && !iszero(event.y) || return Makie.Consume(false)
        bounds = ax.targetlimits[]
        width = maximum(bounds) - minimum(bounds)
        ax.targetlimits[] = Makie.Rect3f(-width/2,width)
        return Makie.process_interaction(scroll_zoom,event,ax)
    end
    show_paths = lift((positions,playing) -> !positions && !playing, positions_only,replaying)
    show_starts = lift((positions,playing) -> positions && !playing, positions_only,replaying)
    show_endpoints = lift(!, replaying)
    palette = Makie.wong_colors()
    paths = [Observable(Point3f[]) for _ in 1:count]
    endpoints = [Observable(Point3f[]) for _ in 1:count]
    endpoint_markers = [Observable(:circle) for _ in 1:count]
    replay_points = [Observable(Point3f[]) for _ in 1:count]
    for i in 1:count
        color = palette[mod1(i, length(palette))]
        lines!(axis, paths[i]; color, linewidth=1.5, visible=show_paths)
        starts = lift(points -> first(points, min(1, length(points))), paths[i])
        scatter!(axis, starts; color, marker=:xcross, markersize=10, visible=show_starts)
        scatter!(axis, endpoints[i]; color, marker=endpoint_markers[i], markersize=9, visible=show_endpoints)
        scatter!(axis, replay_points[i]; color, markersize=8, visible=replaying)
    end
    return (; paths, endpoints, endpoint_markers, replay_points, axis,grating)
end

"""Plot atom paths in three dimensions, in micrometres."""
function plot_trajectories_3d(result)
    figure = Figure(size=(950, 800))
    plot = trajectory_axis(figure[1, 1], result.config.atom_count;cooling_frame=result.config.geometry in (:transverse,:combined))
    update_trajectory_plot!(plot, result)
    return figure
end

# A random direction and a cube-root radial draw give uniform volume density.
function central_load_positions(rng, atom_count, radius)
    return map(1:atom_count) do _
        direction = ntuple(_ -> randn(rng), 3)
        direction .* (radius * cbrt(rand(rng)) / norm(direction))
    end
end

function sampled_populations(result)
    isnothing(result.config.pumping) &&
        throw(ArgumentError("populations require an optical-pumping run"))
    times = sort!(unique!(reduce(vcat, result.times)))
    counts = zeros(Float64, length(times), length(OpticalPumping.LEVELS))
    for (j, history) in enumerate(result.state_history)
        recorded_times = result.times[j]
        frame = 1
        for (i, t) in enumerate(times)
            (result.escaped[j] && t > last(recorded_times) || t >= result.loss_times[j]) && break
            while frame < length(history) && recorded_times[frame+1] <= t
                frame += 1
            end
            if isnothing(result.population_history)
                counts[i, history[frame]] += 1
            else
                counts[i,:] .+= result.population_history[j][frame]
            end
        end
    end
    cumulative_loss = [count(tloss -> tloss <= t, result.loss_times) for t in times]
    cumulative_shelving = [sum(h->searchsortedlast(h,t),result.shelving_times) for t in times]
    cumulative_repumping = [sum(h->searchsortedlast(h,t),result.repumping_times) for t in times]
    return (; times, counts, cumulative_loss, cumulative_shelving, cumulative_repumping)
end

"""Plot the six internal-state counts at the recorded trajectory times."""
function plot_populations(result)
    data = sampled_populations(result)
    figure = Figure(size=(900,700))
    ground = Axis(figure[1,1]; title="¹S₀, F = 1/2", ylabel="Atoms",
                  xticklabelsvisible=false)
    excited = Axis(figure[2,1]; title="³P₁, F′ = 3/2", xlabel="Time (ms)", ylabel="Atoms")
    linkxaxes!(ground,excited)
    colors = Makie.wong_colors()
    labels = ("−1/2","+1/2","−3/2","−1/2","+1/2","+3/2")
    for i in eachindex(labels)
        ax = i <= 2 ? ground : excited
        stairs!(ax,1e3 .* data.times,data.counts[:,i]; step=:post,
                label="mF = $(labels[i])",color=colors[i],linewidth=2)
    end
    axislegend(ground; position=:rt)
    axislegend(excited; position=:rt)
    note = if isnothing(result.population_history)
        "Recorded state counts"
    elseif result.config.geometry in (:transverse,:combined)
        "Expected mF counts in the original grating-frame magnetic basis"
    else
        "Expected laboratory mF counts from recorded spinors"
    end
    if !isnothing(result.config.auxiliary_loss)
        loss = Axis(figure[3,1]; xlabel="Time (ms)",ylabel="Cumulative events")
        excited.xlabelvisible[] = false
        excited.xticklabelsvisible[] = false
        linkxaxes!(excited,loss)
        stairs!(loss,1e3 .* data.times,data.cumulative_loss; step=:post,color=:firebrick,linewidth=2,label="Permanent loss")
        if !isnothing(result.config.repumper)
            stairs!(loss,1e3 .* data.times,data.cumulative_shelving; step=:post,color=:gray,linewidth=2,label="Shelved")
            stairs!(loss,1e3 .* data.times,data.cumulative_repumping; step=:post,color=:steelblue,linewidth=2,label="Repumped")
        end
        axislegend(loss;position=:lt)
    end
    Label(figure[4,1], note * " · escaped atoms leave after their last sample"; fontsize=13)
    return figure
end

function trajectory_viewer(; total_steps=25_000, show_populations=display, show_field=nothing, report_sites=identity, gravity=0.0, atom_count=20)
    count = atom_count
    figure = Figure(size=(1080, 850))
    controls = GridLayout(figure[1, 1])
    display_controls = GridLayout(controls[2, 1:10]; tellwidth=false)
    positions_only = Toggle(display_controls[1, 1]; active=false)
    Label(display_controls[1, 2], "Start/end only (× start, ● end, ◆ lost)")
    replaying = Observable(false)
    replay_label = lift(active -> active ? "Stop replay" : "Replay", replaying)
    replay = Button(display_controls[1, 3]; label=replay_label)
    replay_time = Label(display_controls[1, 4], ""; width=110)
    cartesian_plot = trajectory_axis(figure[2,1],count;positions_only=positions_only.active,replaying)
    transverse_plot = trajectory_axis(figure[2,1],count;positions_only=positions_only.active,replaying,cooling_frame=true)
    plot = Ref{NamedTuple}(cartesian_plot)
    transverse_plot.axis.blockscene.visible[] = false
    transverse_plot.axis.scene.visible[] = false
    latest_result = Ref{Union{Nothing,NamedTuple}}(nothing)
    replay_generation = Ref(0)
    angle = Observable(TRANSVERSE_HALF_ANGLE)
    running = Ref(false)
    angle_label = lift(x -> "θᵦ $(round(1e3x; sigdigits=4)) mrad", angle)
    status = Label(figure[3, 1], "Choose Transverse or Longitudinal, then press Run."; tellwidth=false)
    progress_row = GridLayout(figure[5,1])
    completed_steps = Observable(0)
    progress_label = lift(n->"Timesteps: $n / $total_steps",completed_steps)
    progress_axis = Axis(progress_row[1,1];height=8)
    hidedecorations!(progress_axis)
    hidespines!(progress_axis)
    limits!(progress_axis,0,1,0,1)
    poly!(progress_axis,Rect2f(0,0,1,1);color=:gray85)
    poly!(progress_axis,lift(n->Rect2f(0,0,n/max(total_steps,1),1),completed_steps);color=:steelblue)
    Label(progress_row[1,2],progress_label)
    geometry = Menu(display_controls[4,2];options=[("Choose geometry",:unselected),
                    ("Transverse",:transverse),("Longitudinal",:longitudinal)],default="Choose geometry")
    Label(display_controls[4,1],"Polarizing beams")
    field_button = isnothing(show_field) ? nothing :
        Button(display_controls[4,3:5];label="Fictitious field (xz)")
    if !isnothing(field_button)
        on(field_button.clicks) do _
            mode = geometry.selection[]
            if mode===:unselected
                status.text[] = "Choose Transverse or Longitudinal to view its field."
                return
            end
            try
                lambda = 1e-9*parse(Float64,wavelength.displayed_string[])
                config = initialize_oot(;geometry=mode,auxiliary_wavelength=lambda,auxiliary_half_angle=angle[])
                show_field(config)
            catch err
                status.text[] = sprint(showerror,err)
            end
        end
    end
    angle_down = Button(controls[1, 1]; label="−")
    Label(controls[1, 2], angle_label; width=145)
    angle_up = Button(controls[1, 3]; label="+")
    Label(controls[1, 4], "Auxiliary λ (nm)")
    wavelength = Textbox(controls[1, 5]; stored_string="1479.7", width=100)
    polarizabilities_label = Label(figure[4,1], ""; tellwidth=false)
    conservative = Menu(controls[1, 7];
                        options=[("Stark force off", :off), ("Fixed ground state", :ground),
                                 ("Fixed excited state", :excited), ("Occupied state", :occupied)], default="Stark force off")
    tensor = Toggle(controls[1, 8]; active=false)
    Label(controls[1, 9], "Tensor")
    reload = Button(controls[1, 10]; label="Run / Reload")
    pumping = Toggle(display_controls[1, 5]; active=false)
    Label(display_controls[1, 6], "Optical pumping")
    populations = Button(display_controls[1, 7]; label="Populations")
    auxiliary_loss = Toggle(display_controls[2,1]; active=false)
    Label(display_controls[2,2:4], "Auxiliary scattering")
    repumping = Toggle(display_controls[2,5];active=false)
    Label(display_controls[2,6:7], "Metastable Repumping")
    gravity_toggle = Toggle(display_controls[2,8];active=!iszero(gravity))
    Label(display_controls[2,9], "Gravity")
    on(gravity_toggle.active) do _
        running[] || (status.text[] = "Press Reload to apply these settings.")
    end
    Label(display_controls[3,1:2], "Repump (mW, mm, MHz)")
    repump_settings = Textbox(display_controls[3,3:4]; stored_string="1, 1, 0",width=115)
    Label(display_controls[3,5], "Direction (up or x,y,z)")
    repump_direction = Textbox(display_controls[3,6];stored_string="up",width=85)
    repump_polarization = Menu(display_controls[3,7];options=[("Linear",:linear),("σ⁺",:sigma_plus),("σ⁻",:sigma_minus)],default="Linear")
    on(repumping.active) do _
        running[] || (status.text[] = "Press Reload to apply these settings.")
    end
    on(auxiliary_loss.active) do _
        running[] || (status.text[] = "Press Reload to apply these settings.")
    end
    on(populations.clicks) do _
        result = latest_result[]
        if isnothing(result) || isnothing(result.config.pumping)
            running[] || (status.text[] = "Run with Optical pumping enabled to view populations.")
        else
            show_populations(plot_populations(result))
        end
    end
    on(pumping.active) do _
        running[] || (status.text[] = "Press Reload to apply these settings.")
    end
    on(tensor.active) do _
        running[] || (status.text[] = "Press Reload to apply these settings.")
    end
    on(conservative.selection) do _
        running[] || (status.text[] = "Press Reload to apply these settings.")
    end

    for (button, value, factor, lower, upper) in
        ((angle_down, angle, 0.8, 1e-6, π/2), (angle_up, angle, 1.25, 1e-6, π/2))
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
        result = latest_result[]
        (running[] || isnothing(result)) && return
        current_plot = plot[]
        times = result.times
        duration = maximum(last, times)
        iszero(duration) && return
        replay_generation[] += 1
        generation = replay_generation[]
        for i in eachindex(times)
            current_plot.replay_points[i][] = [first(current_plot.paths[i][])]
        end
        replaying[] = true
        @async begin
            start = time_ns()
            while generation == replay_generation[]
                fraction = min((time_ns()-start)/4e9, 1.0)
                t = fraction * duration
                for i in eachindex(times)
                    frame = searchsortedlast(times[i],t)
                    current_plot.replay_points[i][] = [current_plot.paths[i][][frame]]
                end
                replay_time.text[] = "$(round(t; digits=3)) s"
                fraction == 1 && break
                sleep(1/30)
            end
            generation == replay_generation[] && stop_replay()
        end
    end

    on(geometry.selection) do g
        (running[] || g===:unselected) && return
        transverse = g===:transverse
        nm = transverse ? string(round(1e9*TRANSVERSE_WAVELENGTH;digits=4)) : "1479.7"
        wavelength.stored_string[] = nm
        wavelength.displayed_string[] = nm
        angle[] = TRANSVERSE_HALF_ANGLE
        pumping.active[] = transverse
        tensor.active[] = transverse
        conservative.i_selected[] = transverse ? 4 : 1
        auxiliary_loss.active[] = false
        repumping.active[] = false
        status.text[] = "Press Run to simulate $(transverse ? "Transverse" : "Longitudinal")."
    end
    on(reload.clicks) do _
        running[] && return
        mode = geometry.selection[]
        if mode===:unselected
            status.text[] = "Choose Transverse or Longitudinal before running."
            return
        end
        stop_replay()
        running[] = true
        completed_steps[] = 0
        status.text[] = "Simulating atom trajectories…"
        half_angle = angle[]
        conservative_force = conservative.selection[]
        tensor_enabled = tensor.active[]
        optical_pumping = pumping.active[]
        run_gravity = gravity_toggle.active[] ? (iszero(gravity) ? -9.81 : gravity) : 0.0
        auxiliary_scattering_loss = auxiliary_loss.active[]
        @async try
            auxiliary_wavelength = parse(Float64,wavelength.displayed_string[]) * 1e-9
            metastable_repumping = repumping.active[]
            repump_beam = if metastable_repumping
                power,waist,detuning = parse.(Float64,split(repump_settings.displayed_string[],','))
                direction_text = strip(repump_direction.displayed_string[])
                direction = lowercase(direction_text) == "up" ? nothing :
                            Tuple(parse.(Float64,split(direction_text,',')))
                params = (;power=1e-3power,waist=1e-3waist,detuning=1e6detuning,
                          polarization=repump_polarization.selection[])
                isnothing(direction) ? default_repump_beam(run_gravity,mode===:transverse;params...) :
                    RepumpBeam(;direction,params...)
            else
                nothing
            end
            config = initialize_oot(; geometry=mode, atom_count=count, auxiliary_wavelength,
                                    stimulated_emission=mode===:transverse,
                                    auxiliary_half_angle=half_angle, initial_temperature=10e-6,
                                    conservative_force, tensor_enabled, optical_pumping,
                                    auxiliary_scattering_loss=auxiliary_scattering_loss && mode!==:transverse,
                                    auxiliary_photon_scattering=auxiliary_scattering_loss && mode===:transverse,
                                    metastable_repumping, repump_beam, gravity=run_gravity, total_steps, record_interval=5)
            polarizabilities_label.text[] = @sprintf("αᵥ = %+.4g SI   ·   αₜ = %+.4g SI%s",
                config.trap.excited.alpha_v, config.trap.available_tensor_polarizability,
                tensor_enabled ? "" : " (off)")
            rng = Random.default_rng()
            initial_positions = central_load_positions(rng,count,0.7*well_half_width(config))
            result = simulate(config; rng, initial_positions, yield_interval=100, parallel=true,
                              progress=(n,_)->(completed_steps[]=n))
            if mode===:transverse
                report_containment(result)
                report_sites(result)
            end
            plot[] = mode===:transverse ? transverse_plot : cartesian_plot
            cartesian_plot.axis.blockscene.visible[] = mode!==:transverse
            cartesian_plot.axis.scene.visible[] = mode!==:transverse
            transverse_plot.axis.blockscene.visible[] = mode===:transverse
            transverse_plot.axis.scene.visible[] = mode===:transverse
            update_trajectory_plot!(plot[], result)
            latest_result[] = result
            trapped = findall(result.sustained_containment)
            trapped_summary = isempty(trapped) ? nothing :
                cloud_summary(result.positions[trapped], result.momenta[trapped], config.mass)
            temperature = isnothing(trapped_summary) ? "N/A (no trapped atoms)" :
                @sprintf("%#.3g µK", 1e6 * trapped_summary.kinetic_temperature)
            rms_position = @sprintf("%#.3g µm", 1e6 * result.final.closest_half_rms_position)
            average_position = isnothing(trapped_summary) ? "N/A (no trapped atoms)" :
                @sprintf("(%+#.3g, %+#.3g, %+#.3g) µm", (1e6 .* trapped_summary.mean_position)...)
            status.text[] = "$(length(trapped)) / $count sustained · $(Base.count(result.endpoint_containment)) / $count at endpoint · $(round(result.steps_completed*config.time_step;digits=6)) s simulated · Trapped T = $temperature · Closest-half RMS radius = $rms_position"
            iszero(run_gravity) || (status.text[] *= " · Gravity on")
            if auxiliary_scattering_loss
                losses = Base.count(result.lost)
                exits = Base.count(result.escaped)
                shelved = sum(length,result.shelving_times)
                recovered = sum(length,result.repumping_times)
                status.text[] *= " · Shelved: $shelved · Repumped: $recovered · Lost: $losses · Escaped: $exits"
                println("Shelving events = $shelved · Repumping events = $recovered · Permanent losses = $losses · Mechanical escapes = $exits")
                delays = reduce(vcat,result.repumping_delays)
                isempty(delays) || @printf("Mean repumping delay = %#.3g µs\n",1e6mean(delays))
            end
            println("Final T (trapped) = ", temperature)
            println("Final RMS position (closest half) = ", rms_position)
            println("Final average position (trapped x, y, z) = ", average_position)
        catch err
            status.text[] = sprint(showerror, err)
        finally
            running[] = false
        end
    end
    return (; figure, geometry, field_button, reload, angle_down, angle_up, angle, wavelength, polarizabilities_label, conservative, tensor, pumping, auxiliary_loss, repumping, gravity_toggle, repump_settings, repump_direction, repump_polarization, populations, positions_only, replay, replaying, replay_time, status, completed_steps, plot=cartesian_plot, active_plot=plot, transverse_plot, running)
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

if abspath(PROGRAM_FILE) == (@__FILE__) && !isempty(ARGS)
    length(ARGS) in (2,3) && ARGS[1]=="--geometry" ||
        error("usage: julia OOT.jl --geometry combined|transverse|longitudinal [seed]")
    geometry = Symbol(lowercase(ARGS[2]))
    import Random
    rng = length(ARGS)==3 ? Random.Xoshiro(parse(Int,ARGS[3])) : Random.default_rng()
    config = OOT.initialize_oot(;geometry,initial_temperature=10e-6,total_steps=25_000)
    positions = OOT.central_load_positions(rng,config.atom_count,0.7*OOT.well_half_width(config))
    function show_progress(n,total)
        width = 24
        filled = n*width÷max(total,1)
        print(stderr,'\r', '[', repeat("█",filled), repeat("░",width-filled), "] ",n," / ",total," steps")
    end
    result = OOT.simulate(config;rng,initial_positions=positions,parallel=true,progress=show_progress)
    println(stderr)
    OOT.report_containment(result)
    if geometry===:transverse
        include("OOT2DVisualizer.jl")
        OOT2DVisualizer.report_transverse_trajectories(result)
    end
elseif abspath(PROGRAM_FILE) == (@__FILE__)
    import GLMakie

    GLMakie.activate!()
    population_screen = Ref{Union{Nothing,GLMakie.Screen}}(nothing)
    function show_population_window(figure)
        screen = population_screen[]
        if isnothing(screen) || !isopen(screen)
            screen = GLMakie.Screen(; title="OOT internal-state populations")
            population_screen[] = screen
        end
        display(screen,figure)
    end
    include("OOT2DVisualizer.jl")
    field_screen = Ref{Union{Nothing,GLMakie.Screen}}(nothing)
    function show_field_window(config)
        preview = OOT2DVisualizer.plot_trap_field(config)
        screen = field_screen[]
        if isnothing(screen) || !isopen(screen)
            screen = GLMakie.Screen(;title="OOT fictitious magnetic field")
            field_screen[] = screen
        end
        display(screen,preview.fig)
    end
    viewer = OOT.trajectory_viewer(; show_populations=show_population_window,show_field=show_field_window,
                                   report_sites=OOT2DVisualizer.report_transverse_trajectories)
    screen = display(GLMakie.Screen(; title="OOT atom trajectories"), viewer.figure)
    wait(screen)
end
