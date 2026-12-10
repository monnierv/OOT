module OOTPhysics

using LinearAlgebra

export BeamPair, NormalBeamPair, MirroredBeamPair, Manifold, CoolingPair,
       DEFAULT_PAIRS, DEFAULT_GROUND, DEFAULT_EXCITED, DEFAULT_COOLING,
       beam_geometry, mirrored_pairs, with_polarization, cartesian_cooling,
       evaluate, effective_rate, cooling_response, force_curl, sample_grid, sample_scattering,
       find_equilibria, scattering_equilibria

# Reuse project constants when available. The viewer can also run on its own.
if isfile(joinpath(@__DIR__, "OpticalPhysics.jl"))
    include(joinpath(@__DIR__, "OpticalPhysics.jl"))
    using .OpticalPhysics: C0, HPLANCK, KB
else
    const C0 = 299792458.0
    const HPLANCK = 6.62607015e-34
    const KB = 1.380649e-23
end
const EPS0 = 8.8541878128e-12
const MU_B = 9.2740100783e-24

struct BeamPair
    wavelength::Float64
    powers::NTuple{2,Float64}
    waists::NTuple{2,Float64}
    half_angle::Float64
    phase::Float64
    center::NTuple{2,Float64}
    orientation::Float64
    p_forward::Bool
    matched::Bool

    function BeamPair(; wavelength=1000e-9, powers=(0.01, 0.01), waists=(1e-3, 1e-3),
                      half_angle=0.01, phase=0.0, center=(0.0, 0.0), orientation=0.0,
                      p_forward::Bool=false, matched::Bool=false)
        all(isfinite, (wavelength, powers..., waists..., half_angle, phase, center..., orientation)) ||
            throw(ArgumentError("beam-pair parameters must be finite"))
        wavelength > 0 && all(>(0), waists) && all(>=(0), powers) ||
            throw(ArgumentError("wavelength and waists must be positive, and powers nonnegative"))
        0 <= half_angle <= π/2 || throw(ArgumentError("half-angle must lie between 0 and π/2"))
        new(wavelength, Tuple(powers), Tuple(waists), half_angle, phase, Tuple(center),
            orientation, p_forward, matched)
    end
end

"""Counterpropagating ±y beams crossing the xz slice at their common waist."""
struct NormalBeamPair
    beam::BeamPair
end

NormalBeamPair(; phase=π/2, kwargs...) =
    NormalBeamPair(BeamPair(; half_angle=π/2, phase, kwargs...))

struct Manifold
    alpha_v::Float64
    gF::Float64
    F::Float64
    mF::Float64
    axis::NTuple{3,Float64}

    function Manifold(; alpha_v, gF, F, mF, axis=(1.0, 0.0, 0.0))
        all(isfinite, (alpha_v, gF, F, mF, axis...)) ||
            throw(ArgumentError("manifold parameters must be finite"))
        F > 0 && isinteger(2F) && abs(mF) <= F && isinteger(F - mF) ||
            throw(ArgumentError("invalid F, mF"))
        !iszero(gF) || throw(ArgumentError("a fictitious field requires nonzero gF"))
        axis_norm = norm(axis)
        axis_norm > 0 || throw(ArgumentError("quantization axis must be nonzero"))
        new(alpha_v, gF, F, mF, Tuple(axis) ./ axis_norm)
    end
end

function beam_geometry(pair::BeamPair)
    sr, cr = sincos(pair.orientation)
    s, c = sincos(pair.half_angle)
    rotate(u, v) = (cr*u - sr*v, 0.0, sr*u + cr*v)
    directions = (rotate(s, c), rotate(-s, c))
    s_polarization = (0.0, 1.0, 0.0)
    polarizations = if pair.matched
        p1, p2 = rotate(c, -s), rotate(c, s)
        ((p1 .+ s_polarization) ./ sqrt(2), (p2 .+ s_polarization) ./ sqrt(2))
    else
        pair.p_forward ? (rotate(c, -s), s_polarization) : (s_polarization, rotate(c, s))
    end
    return (; directions, polarizations)
end

struct PairPerturbation
    directions::NTuple{2,NTuple{3,Float64}}
    polarizations::NTuple{2,NTuple{3,ComplexF64}}
    centers::NTuple{2,NTuple{3,Float64}}
end

struct MirroredBeamPair
    beam::BeamPair
    grating::NTuple{3,Float64}
    propagation::NTuple{3,Float64}
    center::NTuple{3,Float64}
    perturbation::Union{Nothing,PairPerturbation}
end

MirroredBeamPair(beam,grating,propagation,center) =
    MirroredBeamPair(beam,grating,propagation,center,nothing)

const X_AXIS = (1.0, 0.0, 0.0)
const Y_AXIS = (0.0, 1.0, 0.0)
const Z_AXIS = (0.0, 0.0, 1.0)

cross3(a, b) = (a[2]*b[3]-a[3]*b[2], a[3]*b[1]-a[1]*b[3], a[1]*b[2]-a[2]*b[1])

function beam_geometry(pair::MirroredBeamPair)
    isnothing(pair.perturbation) || return (;pair.perturbation.directions,pair.perturbation.polarizations)
    a, b = pair.grating, pair.propagation
    s, c = sincos(pair.beam.half_angle)
    return (; directions=(s .* a .+ c .* b, -s .* a .+ c .* b),
            polarizations=(cross3(a,b), c .* a .+ s .* b))
end

"""Split each source's per-beam power equally between its two mirrored copies.

Source slots 1, 2 and 3 supply the x, z and y gratings respectively.
The y grating uses an independent shallow half-angle and the normal source's phase.
Set `half_angle` or `wavelength` to use a shared value for all gratings.
"""
function mirrored_pairs(pairs=DEFAULT_PAIRS; active_pairs=(1,2,3), y_half_angle=0.01, half_angle=nothing, wavelength=nothing)
    gratings, bisectors = (X_AXIS,Z_AXIS,Y_AXIS), (Z_AXIS,Y_AXIS,X_AXIS)
    return Tuple(Iterators.flatten(map(active_pairs) do i
        source = i == 3 ? pairs[i].beam : pairs[i]
        angle = isnothing(half_angle) ? (i == 3 ? y_half_angle : source.half_angle) : half_angle
        beam = BeamPair(; wavelength=something(wavelength,source.wavelength), powers=source.powers ./ 2, source.waists,
                        half_angle=angle, source.phase)
        center = (source.center[1],0.0,source.center[2])
        map(sign -> MirroredBeamPair(beam, gratings[i], sign .* bisectors[i], center), (1,-1))
    end))
end

const TRANSVERSE_AXES = ((1.,0.,0.),(0.,1.,0.),(0.,0.,1.))
const TRANSVERSE_BISECTORS = ((0.,1.,1.),(1.,0.,1.),(1.,1.,0.))
const PAIR_OFFSETS_HZ = (80e6,100e6,120e6)
const COOLING_AXES_3D = (X_AXIS,Y_AXIS,Z_AXIS)
const TRANSVERSE_Q = [1/sqrt(3) 1/sqrt(2) 1/sqrt(6);
                      1/sqrt(3) -1/sqrt(2) 1/sqrt(6);
                      1/sqrt(3) 0. -2/sqrt(6)]
to_cooling_frame(v) = ntuple(i -> sum(j -> TRANSVERSE_Q[j,i]*v[j],1:3),3)
to_grating_frame(v) = ntuple(i -> sum(j -> TRANSVERSE_Q[i,j]*v[j],1:3),3)

# Longitudinal gratings are Cartesian. Transverse gratings are the rotated
# Cartesian triad. Return the original grating index in either case.
rotated_grating(p::MirroredBeamPair) = isapprox(maximum(abs,to_grating_frame(p.grating)),1.;atol=1e-12,rtol=0.)
rotated_grating(p) = false
rotated_gratings(pairs) = any(rotated_grating,pairs)
grating_index(p) = argmax(abs.(rotated_grating(p) ? to_grating_frame(p.grating) : p.grating))
grating_components(pairs,v) = rotated_gratings(pairs) ? to_grating_frame(v) : Tuple(v)
grating_position(pairs,v) = rotated_gratings(pairs) ? to_cooling_frame(v) : Tuple(v)

function transverse_pairs(sources=DEFAULT_PAIRS;active_pairs=(1,2,3),y_half_angle=0.01,half_angle=nothing,power_scale=1.0,wavelength=nothing,waists=nothing)
    # The original UI's slots are x, z, y.
    return map(active_pairs) do slot
        i = (1,3,2)[slot]
        p = slot==3 ? sources[slot].beam : sources[slot]
        shifted_wavelength = C0/(C0/something(wavelength,p.wavelength)+PAIR_OFFSETS_HZ[i])
        angle = something(half_angle,i==2 ? y_half_angle : p.half_angle)
        beam = BeamPair(; wavelength=shifted_wavelength,powers=power_scale .* p.powers,
                        waists=something(waists,p.waists),half_angle=angle,p.phase)
        bisector = TRANSVERSE_BISECTORS[i] ./ sqrt(2)
        MirroredBeamPair(beam,to_cooling_frame(TRANSVERSE_AXES[i]),to_cooling_frame(bisector),
                         to_cooling_frame((p.center[1],0.,p.center[2])))
    end
end

function beam_geometry(::NormalBeamPair)
    return (; directions=(Y_AXIS, -1 .* Y_AXIS), polarizations=(Z_AXIS, X_AXIS))
end

function gaussian_at(beam, index, direction, offset)
    axial = dot(direction, offset)
    radial = offset .- axial .* direction
    waist = beam.waists[index]
    rayleigh = π * waist^2 / beam.wavelength
    expansion = 1 + (axial / rayleigh)^2
    width2 = waist^2 * expansion
    radial_term = 2sum(abs2, radial) / width2
    intensity = 2beam.powers[index] / (π * width2) * exp(-radial_term)
    axial_slope = (radial_term - 1) * 2axial / (rayleigh^2 * expansion)
    return intensity, axial_slope .* direction .- (4 / width2) .* radial
end

function pair_offsets(pair, position, offset)
    if pair isa MirroredBeamPair && !isnothing(pair.perturbation)
        return map(center -> position .- center,pair.perturbation.centers)
    end
    return offset,offset
end

function pair_spin(pair, x, y, z)
    beam = pair isa BeamPair ? pair : pair.beam
    center = pair isa MirroredBeamPair ? pair.center : (beam.center[1],0.0,beam.center[2])
    offset = (x,y,z) .- center
    (k1,k2), (e1,e2) = beam_geometry(pair)
    r1,r2 = pair_offsets(pair,(x,y,z),offset)
    i1, slope1 = gaussian_at(beam, 1, k1, r1)
    i2, slope2 = gaussian_at(beam, 2, k2, r2)
    q = (2π / beam.wavelength) .* (k1 .- k2)
    fringe, cosine = sincos(dot(q,offset) + beam.phase)
    overlap = sqrt(i1) * sqrt(i2)
    # For Re(E exp(-iωt)), the relative phasor of beam 2 is exp(-iΦ).
    # The returned spin is i(E* × E)/2 in intensity-normalized units.
    if pair isa MirroredBeamPair && !isnothing(pair.perturbation)
        phase_factor = complex(cosine,-fringe)
        a = sqrt(i1).*e1
        b = (sqrt(i2)*phase_factor).*e2
        E = a .+ b
        spin = real.((im/2).*cross3(conj.(E),E))
        gradients = ntuple(3) do j
            dE = (slope1[j]/2).*a .+ (slope2[j]/2-im*q[j]).*b
            real.((im/2).*(cross3(conj.(dE),E).+cross3(conj.(E),dE)))
        end
        return (; intensity=sum(abs2,E),spin,gradients)
    end
    amplitude = overlap * fringe
    direction = cross3(e1,e2)
    intensity = max(0.0, i1 + i2 + 2overlap*dot(e1,e2)*cosine)
    gradient = (overlap*cosine) .* q .+ (amplitude/2) .* (slope1 .+ slope2)
    return (; intensity, spin=direction .* amplitude,
            gradients=map(g -> direction .* g, gradient))
end
pair_spin(pair, x, z) = pair_spin(pair, x, 0.0, z)

"""Sum the real, traceless polarization coherency matrices of independent beam pairs."""
function polarization_quadrupole(pairs, position)
    Q = zeros(3,3)
    for pair in pairs
        beam = pair isa BeamPair ? pair : pair.beam
        center = pair isa MirroredBeamPair ? pair.center : (beam.center[1],0.0,beam.center[2])
        offset = position .- center
        (k1,k2), (e1,e2) = beam_geometry(pair)
        r1,r2 = pair_offsets(pair,position,offset)
        i1 = first(gaussian_at(beam,1,k1,r1))
        i2 = first(gaussian_at(beam,2,k2,r2))
        phase = (2π/beam.wavelength)*dot(k1 .- k2,offset) + beam.phase
        if pair isa MirroredBeamPair && !isnothing(pair.perturbation)
            E = sqrt(i1).*e1 .+ (sqrt(i2)*cis(-phase)).*e2
            for j in 1:3, i in 1:3
                Q[i,j] += real(conj(E[i])*E[j]) - (i==j ? sum(abs2,E)/3 : 0.)
            end
            continue
        end
        interference = sqrt(i1)*sqrt(i2)*cos(phase)
        intensity = i1+i2+2interference*dot(e1,e2)
        for j in 1:3, i in 1:3
            Q[i,j] += i1*e1[i]*e1[j] + i2*e2[i]*e2[j] +
                      interference*(e1[i]*e2[j]+e2[i]*e1[j])
        end
        for i in 1:3
            Q[i,i] -= intensity/3
        end
    end
    return Q
end

vector_stark_scale(F) = 1 / (2C0 * EPS0 * F)

function manifold_observables(state, spin, gradients)
    axis = state.axis
    field_coefficient = state.alpha_v * vector_stark_scale(state.F) / (MU_B * state.gF)
    field = field_coefficient .* spin
    field_gradx, field_grady, field_gradz = map(g -> field_coefficient .* g, gradients)
    # Evaluate the equivalent energy directly so gF cancels analytically.
    coefficient = state.alpha_v * state.mF * vector_stark_scale(state.F)
    energy = coefficient * dot(spin, axis)
    force_xyz = map(g -> -coefficient * dot(g, axis), gradients)
    force = (force_xyz[1], force_xyz[3])
    return (; field, field_gradx, field_grady, field_gradz, energy, force, force_xyz)
end

"""Return separate ground/excited fields (T), gradients (T/m), energies (J), forces (N), and shift (Hz)."""
evaluate(pairs, ground, excited, x, z) = evaluate(pairs, ground, excited, x, 0.0, z)

function evaluate(pairs, ground, excited, x, y, z; pair_responses=nothing)
    spin = (0.0, 0.0, 0.0)
    gradients = (spin, spin, spin)
    intensity = 0.0
    weighted_spin = (spin,spin)
    weighted_gradient = (gradients,gradients)
    for (i,pair) in enumerate(pairs)
        contribution = pair_spin(pair, x, y, z)
        intensity += contribution.intensity
        spin = spin .+ contribution.spin
        gradients = map((a,b) -> a .+ b, gradients, contribution.gradients)
        if !isnothing(pair_responses)
            weights = pair_responses[i]
            weighted_spin = ntuple(j->weighted_spin[j].+weights[j].vector.*contribution.spin,2)
            weighted_gradient = ntuple(2) do j
                map((a,b)->a.+weights[j].vector.*b,weighted_gradient[j],contribution.gradients)
            end
        end
    end
    g,e = if isnothing(pair_responses)
        (manifold_observables(ground, spin, gradients),manifold_observables(excited, spin, gradients))
    else
        map((ground,excited),(1,2)) do state,j
            unit = Manifold(;alpha_v=1.,state.gF,state.F,state.mF,state.axis)
            manifold_observables(unit,weighted_spin[j],weighted_gradient[j])
        end
    end
    # pair_spin stores half of i(E* × E) in intensity units.
    spin_intensity = 2 .* spin
    optical_spin = iszero(intensity) ? (0.0,0.0,0.0) : spin_intensity ./ intensity
    return (; ground=g, excited=e, shift=(e.energy - g.energy) / HPLANCK,
            intensity, spin_intensity, optical_spin, position=(x,y,z))
end

# Each source beam's power is split between two mirrored copies.
const DEFAULT_SOURCE_POWERS = (0.1, 0.1)
const DEFAULT_WAISTS = (100e-6, 100e-6)
const DEFAULT_PAIRS = (BeamPair(powers=DEFAULT_SOURCE_POWERS, waists=DEFAULT_WAISTS),
                       BeamPair(powers=DEFAULT_SOURCE_POWERS, waists=DEFAULT_WAISTS,
                                orientation=3π/4, p_forward=true),
                       NormalBeamPair(powers=DEFAULT_SOURCE_POWERS, waists=DEFAULT_WAISTS, phase=0.0))
const DEFAULT_GROUND = Manifold(alpha_v=0.0, gF=-0.000536, F=0.5, mF=0.5)
const DEFAULT_EXCITED = Manifold(alpha_v=4.7e-36, gF=0.995, F=1.5, mF=1.5)

const COOLING_WAVELENGTH = 556e-9
const DEFAULT_COOLING_SATURATION = 0.75
const DEFAULT_COOLING_WAIST = 5e-3

# The cooling Rayleigh length is about 141 m at the default waist.
# Use the transverse Gaussian profile with a constant waist in the atom cloud.
cooling_envelope(transverse_squared, waist) = exp(-2transverse_squared/waist^2)
const HBAR = HPLANCK / (2π)
const COOLING_LINEWIDTH = 2π * 183e3  # angular Γ, rad/s
const COOLING_WAVENUMBER = 2π / COOLING_WAVELENGTH
const COOLING_SATURATION_INTENSITY =
    π * HPLANCK * C0 * COOLING_LINEWIDTH / (3COOLING_WAVELENGTH^3)
const YB171_MASS = 2.838465e-25

"""A counterpropagating pair with detuning in rad/s and peak intensity per beam in W/m²."""
struct CoolingPair
    orientation::Float64
    along_y::Bool
    helicity::Int
    detuning::Float64
    intensity::Float64
    waist::Float64

    function CoolingPair(; orientation=0.0, along_y::Bool=false, helicity=-1, detuning=-2π*120e3, intensity=DEFAULT_COOLING_SATURATION*COOLING_SATURATION_INTENSITY,
                         waist=DEFAULT_COOLING_WAIST)
        all(isfinite, (orientation, detuning, intensity)) && intensity >= 0 ||
            throw(ArgumentError("cooling angle, detuning, and intensity must be finite, with intensity ≥ 0"))
        helicity in (-1, 1) || throw(ArgumentError("forward helicity must be +1 or -1"))
        waist > 0 || throw(ArgumentError("cooling waist radius must be positive"))
        new(orientation, along_y, helicity, detuning, intensity, waist)
    end
end

const DEFAULT_COOLING = (CoolingPair(orientation=π/4), CoolingPair(orientation=-π/4))

# In the effective shared-population model, each beam contributes its
# detuning-weighted saturation to the same population denominator.
detuned_saturation(detuning, saturation, linewidth) =
    saturation / (1 + (2detuning / linewidth)^2)

scattering_scale(total_saturation, linewidth) = linewidth / (2 * (1 + total_saturation))

function effective_rate(detuning, saturation, linewidth=COOLING_LINEWIDTH)
    weight = detuned_saturation(detuning, saturation, linewidth)
    return weight * scattering_scale(weight, linewidth)
end

function saturation_and_slope(detuning, saturation, linewidth)
    weight = detuned_saturation(detuning, saturation, linewidth)
    return weight, -weight * 8detuning / (linewidth^2 + 4detuning^2)
end

"""Radiation pressure in N and its position and velocity derivatives.

With no y pair, the default result is in (x,z) order. With a y pair or
an explicit three-component velocity, the result is in (x,y,z) order.
"""
function cooling_response(sample, excited, cooling, velocity=any(p -> p.along_y, cooling) ?
                          (0.0, 0.0, 0.0) : (0.0, 0.0))
    n = length(velocity)
    if n != 3 && (n != 2 || any(p -> p.along_y, cooling))
        throw(ArgumentError("use (vx,vz) for planar cooling or (vx,vy,vz) for 3D cooling"))
    end
    force = zero.(Tuple(velocity))
    position_jacobian, velocity_jacobian = zeros(n,n), zeros(n,n)
    recoil = HBAR * COOLING_WAVENUMBER
    linewidth = COOLING_LINEWIDTH
    total_saturation = 0.0
    denominator_position = zeros(n)
    denominator_velocity = zeros(n)
    zeeman = excited.gF * MU_B / HBAR
    for pair in cooling
        s, c = sincos(pair.orientation)
        direction = pair.along_y ? Y_AXIS : (c, 0.0, s)
        axis = n == 3 ? direction : (c, s)
        field = sample.excited
        shift = zeeman * dot(field.field, direction)
        columns = n == 3 ? (field.field_gradx, field.field_grady, field.field_gradz) :
                           (field.field_gradx, field.field_gradz)
        gradient = map(col -> zeeman * dot(col, direction), columns)
        offset = COOLING_WAVENUMBER * dot(axis, velocity) + pair.helicity * shift
        position = sample.position
        transverse = position .- dot(position,direction) .* direction
        envelope = cooling_envelope(sum(abs2,transverse),pair.waist)
        log_gradient = -4 .* (n == 3 ? transverse : (transverse[1],transverse[3])) ./ pair.waist^2
        saturation = pair.intensity * envelope / COOLING_SATURATION_INTENSITY
        forward, forward_slope = saturation_and_slope(pair.detuning - offset, saturation, linewidth)
        backward, backward_slope = saturation_and_slope(pair.detuning + offset, saturation, linewidth)
        total_saturation += forward + backward
        force = force .+ (recoil * (forward - backward)) .* axis
        numerator_slope = -recoil * (forward_slope + backward_slope)
        denominator_slope = backward_slope - forward_slope
        for j in 1:n
            dx = pair.helicity * gradient[j]
            dv = axis[j] * COOLING_WAVENUMBER
            denominator_position[j] += denominator_slope * dx + (forward+backward)*log_gradient[j]
            denominator_velocity[j] += denominator_slope * dv
            for i in 1:n
                position_jacobian[i,j] +=
                    (numerator_slope*dx + recoil*(forward-backward)*log_gradient[j])*axis[i]
                velocity_jacobian[i,j] += numerator_slope * axis[i] * dv
            end
        end
    end
    scale = scattering_scale(total_saturation, linewidth)
    force = scale .* force
    for j in 1:n, i in 1:n
        position_jacobian[i,j] = scale * position_jacobian[i,j] -
                                force[i] * denominator_position[j] / (1 + total_saturation)
        velocity_jacobian[i,j] = scale * velocity_jacobian[i,j] -
                                force[i] * denominator_velocity[j] / (1 + total_saturation)
    end
    return (; force, position_jacobian, velocity_jacobian)
end

function cartesian_cooling(cooling)
    return map(enumerate(cooling) |> Tuple) do (i, pair)
        pair.along_y ? pair : CoolingPair(; orientation=(i-1)*π/2,
                                         pair.helicity, pair.detuning, pair.intensity, pair.waist)
    end
end

# Start Newton iterations where both force components change sign in the same
# grid cell. Refine in SI coordinates and reject roots outside the plotted slice.
function find_equilibria(response, xs, zs, force_grid; mass=YB171_MASS, validate=(a,r)->a)
    peak = maximum(norm, force_grid)
    roots = NamedTuple[]
    iszero(peak) && return roots
    dx, dz = abs(xs[2]-xs[1])*1e-6, abs(zs[2]-zs[1])*1e-6
    step = min(dx, dz)
    for j in 1:length(zs)-1, i in 1:length(xs)-1
        corners = (force_grid[i,j], force_grid[i+1,j], force_grid[i,j+1], force_grid[i+1,j+1])
        all(axis -> minimum(f->f[axis], corners) <= 0 <= maximum(f->f[axis], corners), 1:2) ||
            continue
        r = [(xs[i]+xs[i+1])*0.5e-6, (zs[j]+zs[j+1])*0.5e-6]
        for _ in 1:16
            a = response(r...)
            all(isfinite, a.position_jacobian) || break
            sv = svdvals(a.position_jacobian)
            sv[end] > 1e-8 * sv[1] || break
            if norm(a.force) <= 1e-9 * peak
                xs[1]*1e-6 <= r[1] <= xs[end]*1e-6 &&
                    zs[1]*1e-6 <= r[2] <= zs[end]*1e-6 || break
                any(root -> norm(root.position-r) < step*1e-3, roots) && break
                a = validate(a,r)
                isnothing(a) && break
                n = length(a.force)
                dynamics = [zeros(n,n) Matrix{Float64}(I,n,n);
                            a.position_jacobian/mass a.velocity_jacobian/mass]
                eigenvalues = eigvals(dynamics)
                push!(roots, (; position=r, position_jacobian=a.position_jacobian,
                                velocity_jacobian=a.velocity_jacobian, eigenvalues,
                                stable=maximum(real, eigenvalues) < 0))
                break
            end
            update = a.position_jacobian \ collect(a.force)
            r = r - update * min(1.0, 2max(dx,dz)/norm(update))
        end
    end
    return roots
end

function with_polarization(pair::BeamPair, matched)
    return BeamPair(; pair.wavelength, pair.powers, pair.waists, pair.half_angle, pair.phase,
                    pair.center, pair.orientation, pair.p_forward, matched)
end
with_polarization(pair::NormalBeamPair, matched) = pair

# y component of the curl on the xz slice.
function force_curl(response)
    jacobian = response.position_jacobian
    z = size(jacobian,1)
    return jacobian[1,z] - jacobian[z,1]
end

in_plane(v) = (first(v),last(v))

function sample_grid(pairs, ground, excited, bounds, resolution)
    xmin, xmax, zmin, zmax = bounds
    all(isfinite, bounds) && xmin < xmax && zmin < zmax ||
        throw(ArgumentError("region limits must be finite and increasing"))
    all(>=(2), resolution) || throw(ArgumentError("each axis needs at least two sample points"))
    xs = range(xmin, xmax; length=resolution[1])
    zs = range(zmin, zmax; length=resolution[2])
    grid = [evaluate(pairs, ground, excited, x*1e-6, z*1e-6) for x in xs, z in zs]
    return (; xs, zs, grid)
end

"""Sample the in-plane force and Fᵧ (N) and the y curl (N/m) on an xz grid."""
function sample_scattering(grid, excited, cooling)
    responses = map(point -> cooling_response(point, excited, cooling), grid.grid)
    return (; forces=map(r -> in_plane(r.force), responses), curls=force_curl.(responses),
            force_y=map(r -> length(r.force) == 3 ? r.force[2] : 0.0, responses))
end

"""Find force zeros on the y=0 slice and classify their linear stability.

With a y cooling pair, require Fᵧ = 0 at each candidate and classify using
all three spatial and velocity directions.
"""
function scattering_equilibria(grid, pairs, ground, excited, cooling, forces; mass=YB171_MASS)
    isfinite(mass) && mass > 0 || throw(ArgumentError("mass must be finite and positive"))
    response(x,z) = cooling_response(evaluate(pairs, ground, excited, x, z), excited, cooling)
    if !any(p -> p.along_y, cooling)
        return find_equilibria(response, grid.xs, grid.zs, forces; mass)
    end
    function planar_response(x,z)
        a = response(x,z)
        return (; force=in_plane(a.force), position_jacobian=a.position_jacobian[[1,3],[1,3]])
    end
    tolerance = 1e-9 * max(maximum(norm, forces),
                          maximum(p -> norm(cooling_response(p, excited, cooling).force), grid.grid))
    function validate(a,r)
        full = response(r...)
        return norm(full.force) <= tolerance ? full : nothing
    end
    return find_equilibria(planar_response, grid.xs, grid.zs, forces; mass, validate)
end

end
