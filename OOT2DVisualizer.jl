module OOT2DVisualizer

using CairoMakie
using LinearAlgebra

export mirrored_pairs, plot_geometry_comparison, BeamPair, NormalBeamPair, Manifold, CoolingPair, evaluate, plot_viewer, plot_cooling_comparison, plot_polarization_comparison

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

struct MirroredBeamPair
    beam::BeamPair
    grating::NTuple{3,Float64}
    propagation::NTuple{3,Float64}
    center::NTuple{3,Float64}
end

const X_AXIS = (1.0, 0.0, 0.0)
const Y_AXIS = (0.0, 1.0, 0.0)
const Z_AXIS = (0.0, 0.0, 1.0)

cross3(a, b) = (a[2]*b[3]-a[3]*b[2], a[3]*b[1]-a[1]*b[3], a[1]*b[2]-a[2]*b[1])

function beam_geometry(pair::MirroredBeamPair)
    a, b = pair.grating, pair.propagation
    s, c = sincos(pair.beam.half_angle)
    return (; directions=(s .* a .+ c .* b, -s .* a .+ c .* b),
            polarizations=(cross3(a,b), c .* a .+ s .* b))
end

"""Split each source's per-beam power equally between its two mirrored copies.

Source slots 1, 2 and 3 supply the x, z and y gratings respectively.
The y grating uses an independent shallow half-angle and the normal source's phase.
"""
function mirrored_pairs(pairs=DEFAULT_PAIRS; active_pairs=(1,2,3), y_half_angle=0.01)
    gratings, bisectors = (X_AXIS,Z_AXIS,Y_AXIS), (Z_AXIS,X_AXIS,Z_AXIS)
    return Tuple(Iterators.flatten(map(active_pairs) do i
        source = i == 3 ? pairs[i].beam : pairs[i]
        angle = i == 3 ? y_half_angle : source.half_angle
        beam = BeamPair(; source.wavelength, powers=source.powers ./ 2, source.waists,
                        half_angle=angle, source.phase)
        center = (source.center[1],0.0,source.center[2])
        map(sign -> MirroredBeamPair(beam, gratings[i], sign .* bisectors[i], center), (1,-1))
    end))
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

function pair_spin(pair, x, y, z)
    beam = pair isa BeamPair ? pair : pair.beam
    center = pair isa MirroredBeamPair ? pair.center : (beam.center[1],0.0,beam.center[2])
    offset = (x,y,z) .- center
    (k1,k2), (e1,e2) = beam_geometry(pair)
    i1, slope1 = gaussian_at(beam, 1, k1, offset)
    i2, slope2 = gaussian_at(beam, 2, k2, offset)
    q = (2π / beam.wavelength) .* (k1 .- k2)
    fringe, cosine = sincos(dot(q,offset) + beam.phase)
    overlap = sqrt(i1) * sqrt(i2)
    amplitude = overlap * fringe
    direction = cross3(e1,e2)
    intensity = max(0.0, i1 + i2 + 2overlap*dot(e1,e2)*cosine)
    gradient = (overlap*cosine) .* q .+ (amplitude/2) .* (slope1 .+ slope2)
    return (; intensity, spin=direction .* amplitude,
            gradients=map(g -> direction .* g, gradient))
end
pair_spin(pair, x, z) = pair_spin(pair, x, 0.0, z)

function manifold_observables(state, spin, gradients)
    axis = state.axis
    field_coefficient = -state.alpha_v / (2C0 * EPS0 * MU_B * state.gF * state.F)
    field = field_coefficient .* spin
    field_gradx, field_grady, field_gradz = map(g -> field_coefficient .* g, gradients)
    # Evaluate the equivalent energy directly so gF cancels analytically.
    coefficient = -state.alpha_v * state.mF / (2C0 * EPS0 * state.F)
    energy = coefficient * dot(spin, axis)
    force = -coefficient .* (dot(gradients[1], axis), dot(gradients[3], axis))
    return (; field, field_gradx, field_grady, field_gradz, energy, force)
end

"""Return separate ground/excited fields (T), gradients (T/m), energies (J), forces (N), and shift (Hz)."""
evaluate(pairs, ground, excited, x, z) = evaluate(pairs, ground, excited, x, 0.0, z)

function evaluate(pairs, ground, excited, x, y, z)
    spin = (0.0, 0.0, 0.0)
    gradients = (spin, spin, spin)
    intensity = 0.0
    for pair in pairs
        contribution = pair_spin(pair, x, y, z)
        intensity += contribution.intensity
        spin = spin .+ contribution.spin
        gradients = map((a,b) -> a .+ b, gradients, contribution.gradients)
    end
    g = manifold_observables(ground, spin, gradients)
    e = manifold_observables(excited, spin, gradients)
    # pair_spin stores half of i(E* × E) in intensity units.
    spin_intensity = 2 .* spin
    optical_spin = iszero(intensity) ? (0.0,0.0,0.0) : spin_intensity ./ intensity
    return (; ground=g, excited=e, shift=(e.energy - g.energy) / HPLANCK,
            intensity, spin_intensity, optical_spin)
end

const DEFAULT_PAIRS = (BeamPair(), BeamPair(half_angle=0.015, orientation=3π/4, p_forward=true),
                       NormalBeamPair())
const DEFAULT_GROUND = Manifold(alpha_v=1.649e-36, gF=-0.000536, F=0.5, mF=0.5)
const DEFAULT_EXCITED = Manifold(alpha_v=3.15e-39, gF=0.995, F=1.5, mF=1.5)

const COOLING_WAVELENGTH = 556e-9
const HBAR = HPLANCK / (2π)
const COOLING_LINEWIDTH = 2π * 183e3  # angular Γ, rad/s
const COOLING_WAVENUMBER = 2π / COOLING_WAVELENGTH
const COOLING_SATURATION_INTENSITY =
    π * HPLANCK * C0 * COOLING_LINEWIDTH / (3COOLING_WAVELENGTH^3)
const YB171_MASS = 2.838465e-25

"""A counterpropagating pair with detuning in rad/s and uniform intensity per beam in W/m²."""
struct CoolingPair
    orientation::Float64
    helicity::Int
    detuning::Float64
    intensity::Float64

    function CoolingPair(; orientation, helicity=1, detuning=-2π*500e3, intensity=0.05)
        all(isfinite, (orientation, detuning, intensity)) && intensity >= 0 ||
            throw(ArgumentError("cooling angle, detuning, and intensity must be finite, with intensity ≥ 0"))
        helicity in (-1, 1) || throw(ArgumentError("forward helicity must be +1 or -1"))
        new(orientation, helicity, detuning, intensity)
    end
end

const DEFAULT_COOLING = (CoolingPair(orientation=π/4), CoolingPair(orientation=-π/4))

# Independent two-level rates with angular detuning and linewidth.
# The signed excited field projection is the effective Zeeman detuning.
function rate_and_slope(detuning, saturation)
    linewidth = COOLING_LINEWIDTH
    denominator = 1 + saturation + (2detuning / linewidth)^2
    rate = (linewidth / 2) * saturation / denominator
    return rate, -rate * 8detuning / (linewidth^2 * denominator)
end

"""Radiation pressure in N and its derivatives with respect to (x,z) and (vx,vz)."""
function cooling_response(sample, excited, cooling, velocity=(0.0, 0.0))
    force = (0.0, 0.0)
    position_jacobian, velocity_jacobian = zeros(2,2), zeros(2,2)
    recoil = HBAR * COOLING_WAVENUMBER
    zeeman = excited.gF * MU_B / HBAR
    for pair in cooling
        s, c = sincos(pair.orientation)
        axis = (c, s)
        direction = (c, 0.0, s)
        field = sample.excited
        shift = zeeman * dot(field.field, direction)
        gradient = zeeman .* (dot(field.field_gradx, direction), dot(field.field_gradz, direction))
        offset = COOLING_WAVENUMBER * dot(axis, velocity) + pair.helicity * shift
        saturation = pair.intensity / COOLING_SATURATION_INTENSITY
        forward, forward_slope = rate_and_slope(pair.detuning - offset, saturation)
        backward, backward_slope = rate_and_slope(pair.detuning + offset, saturation)
        force = force .+ (recoil * (forward - backward)) .* axis
        slope = -recoil * (forward_slope + backward_slope)
        for j in 1:2, i in 1:2
            position_jacobian[i,j] += slope * axis[i] * pair.helicity * gradient[j]
            velocity_jacobian[i,j] += slope * axis[i] * axis[j] * COOLING_WAVENUMBER
        end
    end
    return (; force, position_jacobian, velocity_jacobian)
end

function cartesian_cooling(cooling)
    return map(cooling, (0.0, π/2)) do pair, angle
        CoolingPair(; orientation=angle, pair.helicity, pair.detuning, pair.intensity)
    end
end

# Start Newton iterations where both force components change sign in the same
# grid cell. Refine in SI coordinates and reject roots outside the plotted slice.
function find_equilibria(response, xs, zs, force_grid; mass=YB171_MASS)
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
                dynamics = [zeros(2,2) Matrix{Float64}(I,2,2);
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

"""Compare local scattering forces at rest for the selected and Cartesian cooling axes."""
function plot_cooling_comparison(data, pairs, ground, excited, cooling; mass=YB171_MASS)
    layouts = (cooling, cartesian_cooling(cooling))
    titles = ("Selected cooling axes", "Cartesian cooling axes")
    return plot_scattering_comparison((data,data), (pairs,pairs), ground, excited, layouts, titles; mass)
end

function with_polarization(pair::BeamPair, matched)
    return BeamPair(; pair.wavelength, pair.powers, pair.waists, pair.half_angle, pair.phase,
                    pair.center, pair.orientation, pair.p_forward, matched)
end
with_polarization(pair::NormalBeamPair, matched) = pair

"""Compare s/p and matched 45° auxiliary polarizations with the same cooling beams."""
function plot_polarization_comparison(data, pairs, ground, excited, cooling; mass=YB171_MASS)
    pair_sets = (map(p -> with_polarization(p,false), pairs),
                 map(p -> with_polarization(p,true), pairs))
    bounds = (first(data.xs),last(data.xs),first(data.zs),last(data.zs))
    grids = map(p -> sample_grid(p, ground, excited, bounds, size(data.grid)), pair_sets)
    return plot_scattering_comparison(grids, pair_sets, ground, excited, (cooling,cooling),
                                      ("Orthogonal linear (s/p)", "Matched 45° linear"); mass)
end

function plot_geometry_comparison(data, original, mirrored, ground, excited, cooling; mass=YB171_MASS)
    bounds = (first(data.xs),last(data.xs),first(data.zs),last(data.zs))
    pair_sets = (original, mirrored)
    grids = map(p -> sample_grid(p, ground, excited, bounds, size(data.grid)), pair_sets)
    return plot_scattering_comparison(grids, pair_sets, ground, excited, (cooling,cooling),
                                      ("Original", "Mirrored"); mass, diagnostics=true)
end

# y component of the curl on the xz slice.
force_curl(response) = response.position_jacobian[1,2] - response.position_jacobian[2,1]

function plot_scattering_comparison(grids, pair_sets, ground, excited, layouts, titles; mass, diagnostics=false)
    isfinite(mass) && mass > 0 || throw(ArgumentError("mass must be finite and positive"))
    data = first(grids)
    responses = map(grids, layouts) do grid, layout
        map(point -> cooling_response(point, excited, layout), grid.grid)
    end
    force_grids = map(a -> map(r -> r.force, a), responses)
    roots = map(pair_sets, layouts, force_grids) do pairs, layout, force_grid
        response(x,z) = cooling_response(evaluate(pairs, ground, excited, x, z), excited, layout)
        find_equilibria(response, data.xs, data.zs, force_grid; mass)
    end
    fig = Figure(size=diagnostics ? (1400, 1080) : (1450, 800))
    peak = maximum(grid -> maximum(norm, grid), force_grids)
    peak = iszero(peak) ? 1e-24 : peak
    stride_x = arrow_indices(data.xs, SCATTERING_ARROW_DENSITY)
    stride_z = arrow_indices(data.zs, SCATTERING_ARROW_DENSITY)
    arrow_scale = min(last(data.xs)-first(data.xs), last(data.zs)-first(data.zs))/49
    for (column, title) in enumerate(titles)
        found = roots[column]
        stable = filter(root -> root.stable, found)
        others = filter(root -> !root.stable, found)
        ax = Axis(fig[1,column]; xlabel="x (μm)", ylabel="z (μm)", aspect=DataAspect(),
                  title="$title · $(length(stable)) stable / $(length(found)) resolved")
        forces = force_grids[column]
        hm = heatmap!(ax, data.xs, data.zs, norm.(forces).*1e24; colorrange=(0,peak*1e24))
        origins = [Point2f(data.xs[i],data.zs[j]) for i in stride_x for j in stride_z]
        directions = [Vec2f((forces[i,j].*(arrow_scale/peak))...) for i in stride_x for j in stride_z]
        arrows2d!(ax, origins, directions; color=:white, shaftwidth=0.9, tipwidth=4, tiplength=4)
        for (points, marker, color) in ((stable,:circle,:white),(others,:xcross,:orange))
            isempty(points) && continue
            scatter!(ax, [Point2f((r.position .* 1e6)...) for r in points];
                     marker, color, strokecolor=:black, strokewidth=1, markersize=9)
        end
        column == 2 && Colorbar(fig[1,3], hm; label="Scattering force magnitude (10⁻²⁴ N)")
    end
    if diagnostics
        fields = map(grid -> map(p -> norm(p.excited.field)*1e6, grid.grid), grids)
        curls = map(a -> force_curl.(a).*1e24, responses)
        for (row, arrays, units, signed) in ((2,fields,"Excited |B| (μT)",false),
                                            (3,curls,"(∇ × F)ᵧ (10⁻²⁴ N/m)",true))
            limit = maximum(a -> maximum(abs,a), arrays)
            limit = iszero(limit) ? 1.0 : limit
            for column in 1:2
                ax = Axis(fig[row,column]; xlabel="x (μm)", ylabel="z (μm)", aspect=DataAspect())
                hm = heatmap!(ax, data.xs, data.zs, arrays[column];
                              colorrange=(signed ? -limit : 0.0,limit),
                              colormap=signed ? :balance : :viridis)
                if row == 2
                    arrows = arrow_data(grids[column], 4, :excited, force_grids[column])
                    arrows2d!(ax, arrows.origins, arrows.directions; color=:white, tipwidth=5)
                end
                column == 2 && Colorbar(fig[row,3],hm; label=units)
            end
        end
    end
    Label(fig[diagnostics ? 4 : 2,1:3], "Independent-beam scattering at rest · white circles: stable · orange crosses: unstable or marginal";
          fontsize=14)
    return (; fig, roots, force_grids, curls=map(a -> force_curl.(a), responses))
end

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

const VIEWS = ("Bₓ", "B𝓏", "|B|", "Field arrows", "Ground energy", "Excited energy",
               "Transition shift", "Bᵧ", "∂Bₓ/∂x", "∂Bᵧ/∂x", "∂B𝓏/∂x",
               "∂Bₓ/∂z", "∂Bᵧ/∂z", "∂B𝓏/∂z", "Scattering force",
               "Auxiliary intensity", "Optical spin x", "Optical spin y", "Optical spin z", "Scattering force curl (y)",
               "∂Bₓ/∂y", "∂Bᵧ/∂y", "∂B𝓏/∂y")
const SCATTERING_VIEW = 15
const SCATTERING_ARROW_DENSITY = 41

arrow_indices(axis, count) =
    round.(Int, range(1, length(axis); length=min(count, length(axis))))

function color_values(grid, mode, manifold, scattering, curls)
    mode == SCATTERING_VIEW && return norm.(scattering) .* 1e24
    mode == 20 && return curls .* 1e24
    return map(grid) do point
        selected = getproperty(point, manifold)
        field = selected.field
        mode == 16 && return point.intensity
        mode >= 21 && return selected.field_grady[mode-20]
        mode >= 17 && return point.optical_spin[mode-16]
        mode >= 9 && return mode <= 11 ? selected.field_gradx[mode-8] : selected.field_gradz[mode-11]
        mode == 1 && return field[1]*1e6
        mode == 2 && return field[3]*1e6
        mode == 8 && return field[2]*1e6
        mode <= 4 && return norm(field)*1e6
        mode == 5 && return point.ground.energy/KB*1e6
        mode == 6 && return point.excited.energy/KB*1e6
        return point.shift
    end
end

function arrow_data(data, mode, manifold, scattering)
    xs, zs, grid = data.xs, data.zs, data.grid
    density = mode == SCATTERING_VIEW ? SCATTERING_ARROW_DENSITY : 17
    ix, iz = arrow_indices(xs, density), arrow_indices(zs, density)
    origins = Point2f[Point2f(xs[i], zs[j]) for i in ix for j in iz]
    vectors = map([(i,j) for i in ix for j in iz]) do (i, j)
        mode == SCATTERING_VIEW && return scattering[i,j]
        b = getproperty(grid[i,j], manifold).field
        return (b[1], b[3])
    end
    scale = min(xs[end]-xs[1], zs[end]-zs[1]) / (mode == SCATTERING_VIEW ? 49 : 26)
    peak = maximum(norm, vectors)
    directions = map(vectors) do v
        divisor = mode == 4 ? norm(v) : peak
        Vec2f((iszero(divisor) ? (0.0, 0.0) : v .* (scale/divisor))...)
    end
    return (; origins, directions)
end

read_values(box, count) = begin
    values = parse.(Float64, strip.(split(box.displayed_string[], ',')))
    length(values) == count || throw(ArgumentError("expected $count comma-separated values"))
    values
end

function pair_from_box(box)
    wavelength, p1, p2, w1, w2, angle, phase, x, z, orientation, order, matched = read_values(box, 12)
    order in (0,1) && matched in (0,1) ||
        throw(ArgumentError("p forward and matched must each be 0 or 1"))
    return BeamPair(; wavelength=wavelength*1e-9, powers=(p1,p2), waists=(w1*1e-3,w2*1e-3),
                    half_angle=angle, phase, center=(x*1e-6,z*1e-6), orientation,
                    p_forward=order == 1, matched=matched == 1)
end

function normal_pair_from_box(box)
    wavelength, p1, p2, w1, w2, phase, x, z = read_values(box, 8)
    return NormalBeamPair(; wavelength=wavelength*1e-9, powers=(p1,p2),
                          waists=(w1*1e-3,w2*1e-3), phase, center=(x*1e-6,z*1e-6))
end

function manifold_from_box(box)
    alpha, g, F, m, x, y, z = read_values(box, 7)
    return Manifold(; alpha_v=alpha, gF=g, F, mF=m, axis=(x,y,z))
end

pair_text(p) = join((p.wavelength*1e9, p.powers..., (w*1e3 for w in p.waists)...,
                     p.half_angle, p.phase, (x*1e6 for x in p.center)..., p.orientation,
                     Int(p.p_forward), Int(p.matched)), ", ")
normal_pair_text(p) = join((p.beam.wavelength*1e9, p.beam.powers...,
                           (w*1e3 for w in p.beam.waists)...,
                           p.beam.phase, (x*1e6 for x in p.beam.center)...), ", ")
manifold_text(m) = join((m.alpha_v, m.gF, m.F, m.mF, m.axis...), ", ")

function plot_viewer(; pairs=DEFAULT_PAIRS, ground=DEFAULT_GROUND, excited=DEFAULT_EXCITED,
                     bounds=(-150.0,150.0,-150.0,150.0), resolution=(301,301),
                     active_pairs=ntuple(identity, length(pairs)), cooling=DEFAULT_COOLING,
                     show_comparison=display, show_settings=display, mirrored=false, y_half_angle=0.01)
    if length(pairs) == 2
        pairs = (pairs..., NormalBeamPair())
    end
    length(pairs) == 3 && pairs[1] isa BeamPair && pairs[2] isa BeamPair &&
        pairs[3] isa NormalBeamPair ||
        throw(ArgumentError("viewer requires two in-plane pairs and a NormalBeamPair"))
    fig = Figure(size=(1450, 1000))
    settings_fig = Figure(size=(1200, 540))
    pair_options = [("Pair 1 only", (1,)), ("Pair 2 only", (2,)), ("Pair 3 only", (3,)),
                    ("Pairs 1 and 2", (1,2)), ("Pairs 1 and 3", (1,3)),
                    ("Pairs 2 and 3", (2,3)), ("All three pairs", (1,2,3))]
    selected = findfirst(option -> last(option) == active_pairs, pair_options)
    isnothing(selected) && throw(ArgumentError("active_pairs must be a nonempty ordered subset of (1, 2, 3)"))
    pair_menu = Menu(fig[1,3]; options=pair_options, default=first(pair_options[selected]))
    geometry = Menu(fig[1,4]; options=[("Original pairs",false),("Mirrored Cartesian pairs",true)],
                    default=mirrored ? "Mirrored Cartesian pairs" : "Original pairs")
    settings = Ref((; pairs=Tuple(pairs), ground, excited, y_half_angle, bounds=Float64.(Tuple(bounds)),
                     resolution=Int.(Tuple(resolution))))
    function sample_selection(settings, selection)
        active = geometry.selection[] ? mirrored_pairs(settings.pairs; active_pairs=selection, settings.y_half_angle) :
                 map(i -> settings.pairs[i], selection)
        return sample_grid(active, settings.ground, settings.excited, settings.bounds, settings.resolution)
    end
    data = Observable(sample_selection(settings[], active_pairs))
    cooling_config = Observable(Tuple(cooling))
    view = Menu(fig[1,1]; options=collect(zip(VIEWS, eachindex(VIEWS))), default=VIEWS[SCATTERING_VIEW])
    manifold = Menu(fig[1,2]; options=[("Ground field", :ground), ("Excited field", :excited)],
                    default="Ground field")
    plot = Axis(fig[2,1:2]; xlabel="x (μm)", ylabel="z (μm)", aspect=DataAspect())
    xs, zs = lift(p -> collect(p.xs), data), lift(p -> collect(p.zs), data)
    plotting_data = lift(data, cooling_config) do p, layout
        responses = map(point -> cooling_response(point, settings[].excited, layout), p.grid)
        (; p..., scattering=map(r -> r.force, responses), curls=force_curl.(responses))
    end
    values = lift((p,m,s)->color_values(p.grid,m,s,p.scattering,p.curls),
                  plotting_data, view.selection, manifold.selection)
    limits = lift(values, view.selection) do vals, mode
        extent = maximum(abs, vals)
        extent = iszero(extent) ? 1.0 : extent
        return mode in (3,4,SCATTERING_VIEW,16) ? (0.0,extent) : (-extent,extent)
    end
    palette = lift(m -> m in (3,4,SCATTERING_VIEW,16) ? :viridis : :balance, view.selection)
    hm = heatmap!(plot, xs, zs, values; colorrange=limits, colormap=palette)
    units = lift(view.selection) do m
        m == SCATTERING_VIEW && return "Scattering force at rest (10⁻²⁴ N)"
        m == 16 && return "Auxiliary intensity (W/m²)"
        17 <= m <= 19 && return "Normalized optical spin"
        m == 20 && return "(∇ × F)ᵧ (10⁻²⁴ N/m)"
        m >= 9 && return "Signed magnetic field gradient (T/m)"
        (m <= 4 || m == 8) ? "Equivalent field (μT)" :
            m <= 6 ? "Vector Stark energy / kB (μK)" : "Differential frequency (Hz)"
    end
    Colorbar(fig[2,3], hm; label=units)
    # Keep the origin and direction arrays in sync when the view changes density.
    # Two arrow plots let each recipe retain its own number of arrows.
    arrows = lift((p,s)->arrow_data(p,4,s,p.scattering), plotting_data, manifold.selection)
    arrows2d!(plot, lift(a->a.origins, arrows), lift(a->a.directions, arrows);
              visible=lift(==(4), view.selection),
              color=:white, shaftwidth=1.3, tipwidth=6, tiplength=6)
    scattering_arrows = lift(p -> arrow_data(p, SCATTERING_VIEW, :excited, p.scattering), plotting_data)
    arrows2d!(plot, lift(a->a.origins, scattering_arrows), lift(a->a.directions, scattering_arrows);
              visible=lift(==(SCATTERING_VIEW), view.selection),
              color=:white, shaftwidth=0.9, tipwidth=4, tiplength=4)

    controls = GridLayout(settings_fig[1,1:3])
    pair_label = "λ (nm), P₁, P₂ (W), w₁, w₂ (mm), θb, phase (rad), x, z (μm), rotation (rad), p forward, matched (0/1)"
    state_label = "αv (SI), gF, F, mF, bₓ, bᵧ, b𝓏"
    fields = (
        ("Pair 1 · " * pair_label, pair_text(pairs[1])),
        ("Pair 2 · " * pair_label, pair_text(pairs[2])),
        ("Pair 3 (±y) · λ (nm), P₁, P₂ (W), w₁, w₂ (mm), phase (rad), x, z (μm)", normal_pair_text(pairs[3])),
        ("Ground · " * state_label, manifold_text(ground)),
        ("Excited · " * state_label, manifold_text(excited)),
        ("Region · x min, x max, z min, z max (μm), Nx, Nz", join((bounds...,resolution...), ", ")),
    )
    boxes = map(enumerate(fields) |> collect) do (row,(label,value))
        Label(controls[row,1], label; halign=:left, fontsize=14)
        Textbox(controls[row,2]; stored_string=value, width=515)
    end
    Label(controls[7,1], "Mirrored y grating half-angle (rad)"; halign=:left, fontsize=14)
    y_angle_box = Textbox(controls[7,2]; stored_string=string(y_half_angle), width=515)
    apply = Button(settings_fig[2,1]; label="Apply settings")
    status = Label(settings_fig[2,2:3], ""; tellwidth=false, halign=:left)
    on(pair_menu.selection) do selection
        data[] = sample_selection(settings[], selection)
    end
    on(_ -> (data[] = sample_selection(settings[], pair_menu.selection[])), geometry.selection)
    on(apply.clicks) do _
        try
            p = (pair_from_box(boxes[1]), pair_from_box(boxes[2]), normal_pair_from_box(boxes[3]))
            g, e = manifold_from_box(boxes[4]), manifold_from_box(boxes[5])
            region = read_values(boxes[6], 6)
            angle = only(read_values(y_angle_box, 1))
            0 <= angle <= π/2 || throw(ArgumentError("y half-angle must lie between 0 and π/2"))
            updated = (; pairs=p, ground=g, excited=e, y_half_angle=angle, bounds=Tuple(region[1:4]),
                       resolution=(Int(region[5]), Int(region[6])))
            updated_grid = sample_selection(updated, pair_menu.selection[])
            selected_cooling = read_cooling()
            settings[] = updated
            data[] = updated_grid
            cooling_config[] = selected_cooling
            autolimits!(plot)
            status.text[] = ""
        catch err
            status.text[] = sprint(showerror, err)
        end
    end
    cooling_controls = GridLayout(settings_fig[3,1:3])
    cooling_boxes = map(enumerate(cooling) |> collect) do (i, pair)
        Label(cooling_controls[i,1], "556 nm pair $i · angle (°), forward helicity ±1, detuning (kHz), intensity (W/m²)";
              halign=:left, fontsize=14)
        Textbox(cooling_controls[i,2]; width=340,
            stored_string=join((rad2deg(pair.orientation), pair.helicity, pair.detuning/(2π*1000), pair.intensity), ", "))
    end
    function read_cooling()
        return Tuple(map(cooling_boxes) do box
            angle, helicity, detuning, intensity = read_values(box, 4)
            CoolingPair(; orientation=deg2rad(angle), helicity=Int(helicity),
                        detuning=2π*1000*detuning, intensity)
        end)
    end
    open_settings = Button(fig[3,1]; label="Parameters…")
    on(open_settings.clicks) do _
        show_settings(settings_fig)
    end
    compare = Button(fig[3,2]; label="Compare cooling axes")
    compare_polarization = Button(fig[3,3]; label="Compare polarizations")
    compare_geometry = Button(fig[3,4]; label="Compare geometries")
    comparison_status = Label(fig[4,1:3], ""; tellwidth=false, halign=:left)
    function show_force_comparison(plotter)
        try
            config = read_cooling()
            cooling_config[] = config
            applied = settings[]
            active = map(i -> applied.pairs[i], pair_menu.selection[])
            if plotter === plot_geometry_comparison || (plotter === plot_cooling_comparison && geometry.selection[])
                mirrored_active = mirrored_pairs(applied.pairs; active_pairs=pair_menu.selection[], applied.y_half_angle)
                comparison = plotter === plot_geometry_comparison ?
                    plotter(data[], active, mirrored_active, applied.ground, applied.excited, config) :
                    plotter(data[], mirrored_active, applied.ground, applied.excited, config)
            else
                comparison = plotter(data[], active, applied.ground, applied.excited, config)
            end
            show_comparison(comparison.fig)
            comparison_status.text[] = ""
        catch err
            comparison_status.text[] = sprint(showerror, err)
        end
    end
    on(_ -> show_force_comparison(plot_cooling_comparison), compare.clicks)
    on(_ -> show_force_comparison(plot_polarization_comparison), compare_polarization.clicks)
    on(_ -> show_force_comparison(plot_geometry_comparison), compare_geometry.clicks)
    Label(fig[5,1:3], "Scattering uses the excited-state field at zero velocity and independent-beam rates.";
          fontsize=14)
    return (; fig, settings_fig, open_settings, view, manifold, pair_menu, data, boxes, apply,
            status, cooling_boxes, compare, compare_polarization, compare_geometry, geometry, y_angle_box, comparison_status)
end

end

if abspath(PROGRAM_FILE) == (@__FILE__) || isinteractive()
    import GLMakie
    GLMakie.activate!()
    settings_screen = Ref{Union{Nothing,GLMakie.Screen}}(nothing)
    function show_settings_window(figure)
        existing = settings_screen[]
        if isnothing(existing) || !isopen(existing)
            settings_screen[] = display(GLMakie.Screen(; title="OOT 2D Parameters"), figure)
        else
            GLMakie.GLFW.ShowWindow(existing.glscreen)
        end
    end
    panel = OOT2DVisualizer.plot_viewer(
        show_settings=show_settings_window,
        show_comparison=figure -> display(GLMakie.Screen(; title="556 nm scattering force"), figure))
    screen = display(GLMakie.Screen(; title="OOT 2D Vector Stark Viewer"), panel.fig)
    isinteractive() || wait(screen)
end
