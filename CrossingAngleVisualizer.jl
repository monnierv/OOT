using CairoMakie

# Two orthogonal grating axes from the illustrative model in BFieldVisualizer.jl.
const λ = 399e-9               # wavelength (m)
const σ = 1e-3                 # transverse Gaussian intensity width (m)
const I₀ = 10e-3 / (π * σ^2)    # peak intensity per beam (W/m²), as in the source model
const αv = 5e-36                # illustrative vector polarizability in SI units
const mF = 0.5                  # fixed spin projection along the x-z bisector
const mass = 2.838465e-25       # Yb-171 mass (kg), from Atom.jl
const c = 299792458.0
const ε₀ = 8.8541878128e-12
const kB = 1.380649e-23

# θb is the half-angle between the wavevectors. The full crossing angle is 2θb.
grating_wavevector(θb) = (4π / λ) * sin(θb)

# Treat the two pairs as independent gratings with no cross-pair interference.
# Choose the phase of each pair so the origin is a fixed-spin potential minimum.
# This signed vector-light-shift intensity is a proxy for U, via U = -coupling * Ieff.
const coupling = abs(mF * αv) / (c * ε₀)
const spin_projection = 1 / sqrt(2)  # onto each of the two grating axes

function pair_intensity(along_grating, across_grating, θb)
    # Geometric mean of the Gaussian intensities for one pair.
    distance_squared = (along_grating * cos(θb))^2 + (across_grating * sin(θb))^2
    envelope = exp(-distance_squared / (2σ^2))
    return I₀ * envelope * cos(grating_wavevector(θb) * along_grating)
end

function effective_intensity(x, z, θb)
    return spin_projection * (pair_intensity(x, z, θb) + pair_intensity(z, x, θb))
end

function axial_frequency(θb)
    # The two axes have identical curvature. Along either axis, the Gaussian
    # contributions from both pairs sum to 1/σ².
    curvature = coupling * spin_projection * I₀ * (grating_wavevector(θb)^2 + 1 / σ^2)
    return sqrt(curvature / mass) / (2π)
end

function plot_crossing_angle()
    half_angles = (0.005, 0.01, 0.02)  # radians
    x_um = range(-70.0, 70.0, length=801)
    z_um = x_um
    fig = Figure(size=(1200, 730))
    peak_intensity = 2 * spin_projection * I₀

    for (column, θb) in enumerate(half_angles)
        spacing_um = round(2π / grating_wavevector(θb) * 1e6; digits=1)
        ax = Axis(fig[1, column];
            xlabel="x (μm)",
            ylabel="z (μm)",
            title="θb = $θb rad, spacing = $spacing_um μm",
            aspect=DataAspect())
        intensity = [effective_intensity(x * 1e-6, z * 1e-6, θb)
                     for x in x_um, z in z_um]
        heatmap!(ax, x_um, z_um, intensity;
            colormap=:balance, colorrange=(-peak_intensity, peak_intensity))
    end
    Colorbar(fig[1, 4]; colormap=:balance, limits=(-peak_intensity, peak_intensity),
        label="Effective vector intensity (W/m²)")

    nominal_depth_μK = round(2 * coupling * spin_projection * I₀ / kB * 1e6; sigdigits=3)
    ax = Axis(fig[2, 1:3];
        xlabel="Crossing half-angle θb (mrad)",
        ylabel="Harmonic frequency (Hz)",
        title="Central well: fₓ = f_z · nominal depth per axis = $nominal_depth_μK μK")
    θb_range = range(0.0, maximum(half_angles), length=301)
    lines!(ax, 1e3 .* θb_range, axial_frequency.(θb_range))
    scatter!(ax, 1e3 .* collect(half_angles), collect(axial_frequency.(half_angles)))

    return fig
end

function interactive_crossing_angle()
    fig = Figure(size=(1050, 600))
    angles_mrad = 0.0:0.1:20.0
    slider = Slider(fig[2, 1:3]; range=angles_mrad, startvalue=10.0)
    x_um = range(-70.0, 70.0; length=401)
    peak_intensity = 2 * spin_projection * I₀

    intensity = lift(slider.value) do angle
        [effective_intensity(x * 1e-6, z * 1e-6, angle * 1e-3)
         for x in x_um, z in x_um]
    end
    selection = lift(slider.value) do angle
        θb = angle * 1e-3
        spacing = iszero(angle) ? "No lattice fringes" :
            "Spacing: $(round(2π / grating_wavevector(θb) * 1e6; digits=1)) μm"
        frequency = round(axial_frequency(θb); digits=1)
        "Half-angle: $angle mrad    ·    $spacing    ·    Frequency: $frequency Hz"
    end
    Label(fig[3, 1:3], selection)

    field_axis = Axis(fig[1, 1]; xlabel="x (μm)", ylabel="z (μm)", aspect=DataAspect())
    field = heatmap!(field_axis, x_um, x_um, intensity;
        colormap=:balance, colorrange=(-peak_intensity, peak_intensity))
    Colorbar(fig[1, 2], field; label="Effective vector intensity (W/m²)")

    depth_μK = round(2 * coupling * spin_projection * I₀ / kB * 1e6; sigdigits=3)
    frequency_axis = Axis(fig[1, 3];
        xlabel="Crossing half-angle θb (mrad)",
        ylabel="Harmonic frequency along either axis (Hz)",
        title="Nominal lattice depth per axis: $depth_μK μK")
    lines!(frequency_axis, angles_mrad, axial_frequency.(angles_mrad .* 1e-3))
    marker = lift(slider.value) do angle
        [Point2f(angle, axial_frequency(angle * 1e-3))]
    end
    scatter!(frequency_axis, marker; color=:orangered, markersize=14)

    return (; fig, slider, intensity, marker)
end

if abspath(PROGRAM_FILE) == (@__FILE__) && "--static" in ARGS
    save(joinpath(@__DIR__, "crossing_angle_trap.png"), plot_crossing_angle())
elseif abspath(PROGRAM_FILE) == (@__FILE__) || isinteractive()
    # IDEs typically include this file from an interactive Julia session.
    import GLMakie
    GLMakie.activate!()
    panel = interactive_crossing_angle()
    screen = display(GLMakie.Screen(; title="Crossing Angle Visualizer"), panel.fig)
    # Keep a standalone script alive without blocking the IDE's REPL.
    isinteractive() || wait(screen)
end
