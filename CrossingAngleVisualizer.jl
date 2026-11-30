using CairoMakie
using Printf

if !isdefined(@__MODULE__, :OOT)
    include(joinpath(@__DIR__, "OOT.jl"))
end
using .OOT: initialize_oot
using .OpticalPhysics: KB, stark_energy, grating_wavevector

const POTENTIAL_UNITS = 1e6 / KB # J → μK
const POTENTIAL_STATES = [
    (state <= 2 ? "¹S₀" : "³P₁") *
    "  F=$(OOT.F_LEVEL[state]), mF=$(OOT.TWO_M[state] / 2)"
    for state in eachindex(OOT.TWO_M)
]

# In each pair the two wavevectors straddle an in-plane bisector by θb.
# The first pair has Δk along x, the second along y. At θb = π/2 their
# directions are ±x and ±y. A fixed quantization axis points along (x+y)/√2.
# Each pair uses orthogonal linear s/p polarizations, with a relative phase
# that puts an optical-spin extremum at the waist center. Distinct pairs
# are independently summed, as for pairs with a sufficient frequency offset.
function pair_observables(along, across, config, sine, cosine, wavevector)
    transverse_s = cosine * along + sine * across
    transverse_p = cosine * along - sine * across
    peak_per_beam = config.fictitious_intensity / 2
    amplitude_s = exp(-0.25 * (transverse_s / config.fictitious_sigma)^2)
    amplitude_p = exp(-0.25 * (transverse_p / config.fictitious_sigma)^2)
    intensity_p = peak_per_beam * amplitude_p^2
    intensity = peak_per_beam * amplitude_s^2 + intensity_p

    # Projection of i(E* × E) and of the p polarization onto (x+y)/√2.
    spin_intensity = 2peak_per_beam * amplitude_s * amplitude_p *
                     (sine + cosine) / sqrt(2) * cos(wavevector * along)
    pi_intensity = intensity_p * (cosine - sine)^2 / 2
    return (; intensity, spin_intensity, pi_intensity)
end

function planar_potential(x, y, config, state, sine, cosine, wavevector)
    first = pair_observables(x, y, config, sine, cosine, wavevector)
    second = pair_observables(y, x, config, sine, cosine, wavevector)
    intensity = first.intensity + second.intensity
    iszero(intensity) && return -config.mass * config.gravity * x
    spin = (first.spin_intensity + second.spin_intensity) / intensity
    pi_fraction = (first.pi_intensity + second.pi_intensity) / intensity
    as, av, at = config.polarizabilities[state <= 2 ? 1 : 2]
    return stark_energy(as, av, at, intensity, OOT.F_LEVEL[state], OOT.TWO_M[state] / 2,
                        spin, pi_fraction) - config.mass * config.gravity * x
end

function potential_slice(config, state, half_angle, x_um, y_um)
    sine, cosine = sincos(half_angle)
    wavevector = grating_wavevector(OOT.polarizability_wavelength, half_angle)
    return [POTENTIAL_UNITS * planar_potential(x * 1e-6, y * 1e-6, config, state,
                sine, cosine, wavevector) for x in x_um, y in y_um]
end

function potential_limits(values)
    extent = maximum(abs, values)
    extent = iszero(extent) ? 1.0 : extent
    return (-extent, extent)
end

function axial_well(x_um, energy, mass)
    minima = [i for i in 2:(length(energy) - 1)
              if energy[i-1] > energy[i] <= energy[i+1] ||
                 energy[i-1] >= energy[i] < energy[i+1]]
    isempty(minima) && return "No axial minimum in view"
    i = minima[argmin(abs.(x_um[minima]))]
    dx = step(x_um) * 1e-6
    curvature = (energy[i-1] - 2energy[i] + energy[i+1]) / (POTENTIAL_UNITS * dx^2)
    frequency = sqrt(curvature / mass) / (2π)

    maxima = [j for j in 2:(length(energy) - 1)
              if energy[j-1] < energy[j] >= energy[j+1] ||
                 energy[j-1] <= energy[j] > energy[j+1]]
    left = findlast(<(i), maxima)
    right = findfirst(>(i), maxima)
    readout = @sprintf("Nearest axial well at x ≈ %.2f μm   ·   fₓ ≈ %.2f Hz", x_um[i], frequency)
    if !isnothing(left) && !isnothing(right)
        depth = min(energy[maxima[left]], energy[maxima[right]]) - energy[i]
        readout *= @sprintf("   ·   lower axial barrier ≈ %.3f μK", depth)
    end
    return readout
end

"""Compare three angles on the same spatial and energy scales."""
function plot_crossing_angle(config=initialize_oot(); state=2)
    full_angles = (60, 120, 180)
    x_um = range(-1.5, 1.5; length=601)
    potentials = [potential_slice(config, state, deg2rad(angle / 2), x_um, x_um)
                  for angle in full_angles]
    extent = maximum(values -> maximum(abs, values), potentials)
    limits = potential_limits((extent,))
    fig = Figure(size=(1200, 730))
    Label(fig[0, 1:3], "Four-beam 1000 nm potential in the x–y plane · $(POTENTIAL_STATES[state])")

    for (column, (angle, energy)) in enumerate(zip(full_angles, potentials))
        ax = Axis(fig[1, column]; xlabel="x (μm)", ylabel="y (μm)",
                  title="Full crossing angle $(angle)°", aspect=DataAspect())
        heatmap!(ax, x_um, x_um, energy; colormap=:balance, colorrange=limits)
    end
    Colorbar(fig[1, 4]; colormap=:balance, limits, label="Potential U/kᵦ (μK)")

    cut = Axis(fig[2, 1:3]; xlabel="x (μm)", ylabel="Potential U/kᵦ (μK)", title="Axial cut at y = 0")
    for (angle, energy) in zip(full_angles, potentials)
        lines!(cut, x_um, view(energy, :, (length(x_um) + 1) ÷ 2); label="$(angle)°")
    end
    axislegend(cut)
    return fig
end

function interactive_crossing_angle(config=initialize_oot(crossing_half_angle=π/2))
    fig = Figure(size=(1050, 740))
    full_angles = 0.0:1.0:180.0
    Label(fig[0, 1], "Internal state"; halign=:left)
    menu = Menu(fig[0, 2:3]; options=collect(zip(POTENTIAL_STATES, eachindex(POTENTIAL_STATES))),
                default=POTENTIAL_STATES[2])
    slider = Slider(fig[3, 1:2]; range=full_angles, startvalue=2 * rad2deg(abs(config.crossing_half_angle)))

    slice = lift(slider.value, menu.selection) do angle, state
        half_angle = deg2rad(angle / 2)
        period_um = iszero(angle) ? Inf : 1e6 * OOT.polarizability_wavelength / (2sin(half_angle))
        # Use equal coordinate scales and resolve individual wells.
        extent_um = clamp(1.5 * period_um, 1.5, max(1.5, 3e6 * config.fictitious_sigma))
        xy_um = range(-extent_um, extent_um; length=401)
        energy = potential_slice(config, state, half_angle, xy_um, xy_um)
        axial = view(energy, :, (length(xy_um) + 1) ÷ 2)
        return (; x_um=xy_um, energy, axial)
    end
    x_um = lift(s -> s.x_um, slice)
    energy = lift(s -> s.energy, slice)
    axial = lift(s -> s.axial, slice)

    map_axis = Axis(fig[1, 1:2]; xlabel="x (μm)", ylabel="y (μm)",
                    title="Four-beam 1000 nm potential in the x–y plane", aspect=DataAspect())
    field = heatmap!(map_axis, x_um, x_um, energy;
                     colormap=:balance, colorrange=lift(potential_limits, energy))
    Colorbar(fig[1, 3], field; label="Potential U/kᵦ (μK)")
    cut = Axis(fig[2, 1:2]; xlabel="x (μm)", ylabel="Potential U/kᵦ (μK)", title="Axial cut at y = 0")
    lines!(cut, x_um, axial)
    linkxaxes!(map_axis, cut)
    on(slice) do _
        autolimits!(map_axis)
        autolimits!(cut)
    end

    Label(fig[3, 3], lift(a -> @sprintf("Full crossing angle %.0f°", a), slider.value))
    Label(fig[4, 1:3], lift(s -> axial_well(s.x_um, s.axial, config.mass), slice))

    return (; fig, slider, menu, energy)
end

if abspath(PROGRAM_FILE) == (@__FILE__) || isinteractive()
    viewer_config = initialize_oot(crossing_half_angle=π/2, tabulated_auxiliary="--tabulated" in ARGS)
    if "--static" in ARGS
        save(joinpath(@__DIR__, "crossing_angle_trap.png"), plot_crossing_angle(viewer_config))
    else
        import GLMakie
        GLMakie.activate!()
        panel = interactive_crossing_angle(viewer_config)
        screen = display(GLMakie.Screen(; title="Crossing Angle Visualizer"), panel.fig)
        isinteractive() || wait(screen)
    end
end
