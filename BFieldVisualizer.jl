if !isdefined(@__MODULE__, :Atom)
    include(joinpath(@__DIR__, "Atom.jl"))
end
if !isdefined(@__MODULE__, :Polarizability)
    include(joinpath(@__DIR__, "Polarizability.jl"))
end

using CairoMakie
using LinearAlgebra
using .Atom
using .Polarizability
using .OpticalPhysics
using .OpticalPhysics: ILLUSTRATIVE_VECTOR_POLARIZABILITY

const αv = ILLUSTRATIVE_VECTOR_POLARIZABILITY
const field_state = first(YB171.states) # ¹S₀, F=1/2
const gF = hyperfine_lande(YB171, field_state)
const F = f_value(field_state)
const P = 10e-3  # power per beam (W)
const waist = 1e-3  # 1/e² intensity radius (m)
const λ = 399e-9
const θb = 0.01  # half-angle between the wavevectors
const k = 2π / λ

# Each pair is mutually coherent. Distinct pairs are independently summed
# (e.g. laser offsets fast compared to the atomic response).
const lasers = map(1:3) do axis
    grating = [Float64(i == axis) for i in 1:3]
    bisector = [Float64(i == mod1(axis + 1, 3)) for i in 1:3]
    first = cos(θb) .* bisector + sin(θb) .* grating
    second = cos(θb) .* bisector - sin(θb) .* grating
    s = cross(bisector, grating)
    return (GaussianBeam(P, waist, λ, zeros(3), first, s),
            GaussianBeam(P, waist, λ, zeros(3), second, cross(s, second)))
end

function total_B_fict(pos, pairs)
    total = zeros(3)
    for pair in pairs
        # Plane-wave phases across the waist region. Gaussian intensity
        # includes diffraction, while wavefront curvature and Gouy phase are omitted.
        fields = map(pair) do beam
            intensity, _ = gaussian_intensity_gradient(beam, pos)
            sqrt(intensity) .* beam.polarization .* cis(k * dot(beam.direction, pos))
        end
        optical = coherent_observables(fields)
        total .+= fictitious_field(αv, 1.0, F, gF, optical.spin_intensity)
    end
    return total
end

# ============================================================
# 6. Plot fictitious magnetic field as vector arrows
#    in three 2D slices
# ============================================================

function plot_fictitious_field()

    fig = Figure(size = (1500, 550))

    # --------------------------------------------------------
    # Spatial grids
    # --------------------------------------------------------

    x_range = range(-2π / abs(grating_wavevector(λ, θb)), 2π / abs(grating_wavevector(λ, θb)); length=21)
    y_range = range(-2π / abs(grating_wavevector(λ, θb)), 2π / abs(grating_wavevector(λ, θb)); length=21)
    z_range = range(-2π / abs(grating_wavevector(λ, θb)), 2π / abs(grating_wavevector(λ, θb)); length=21)

    # --------------------------------------------------------
    # Store coordinates, vector components and magnitudes
    # --------------------------------------------------------

    # x-y plane: show Bx and By
    xs_xy = Float64[]
    ys_xy = Float64[]
    Bx_xy = Float64[]
    By_xy = Float64[]
    mag_xy = Float64[]

    # y-z plane: show By and Bz
    ys_yz = Float64[]
    zs_yz = Float64[]
    By_yz = Float64[]
    Bz_yz = Float64[]
    mag_yz = Float64[]

    # z-x plane: show Bz and Bx
    zs_zx = Float64[]
    xs_zx = Float64[]
    Bz_zx = Float64[]
    Bx_zx = Float64[]
    mag_zx = Float64[]


    # --------------------------------------------------------
    # Calculate field in x-y plane (z = 0)
    # --------------------------------------------------------

    for x in x_range
        for y in y_range

            pos = [x, y, 0.0]
            B = total_B_fict(pos, lasers)

            push!(xs_xy, x)
            push!(ys_xy, y)

            push!(Bx_xy, B[1])
            push!(By_xy, B[2])

            push!(mag_xy, hypot(B[1], B[2]))

        end
    end


    # --------------------------------------------------------
    # Calculate field in y-z plane (x = 0)
    # --------------------------------------------------------

    for y in y_range
        for z in z_range

            pos = [0.0, y, z]
            B = total_B_fict(pos, lasers)

            push!(ys_yz, y)
            push!(zs_yz, z)

            push!(By_yz, B[2])
            push!(Bz_yz, B[3])

            push!(mag_yz, hypot(B[2], B[3]))

        end
    end


    # --------------------------------------------------------
    # Calculate field in z-x plane (y = 0)
    # --------------------------------------------------------

    for z in z_range
        for x in x_range

            pos = [x, 0.0, z]
            B = total_B_fict(pos, lasers)

            push!(zs_zx, z)
            push!(xs_zx, x)

            push!(Bz_zx, B[3])
            push!(Bx_zx, B[1])

            push!(mag_zx, hypot(B[3], B[1]))

        end
    end


    # --------------------------------------------------------
    # Common colour scale
    # --------------------------------------------------------

    max_B = maximum([
        maximum(mag_xy),
        maximum(mag_yz),
        maximum(mag_zx)
    ])

    if max_B == 0
        max_B = 1.0
    end

    # Scale arrows to a convenient display length.
    # This changes only the displayed arrow lengths,
    # not the field magnitudes used for the colours.

    arrow_spacing = step(x_range)
    target_length = 0.7 * arrow_spacing

    function scaled_arrows(u, v)

        max_component = maximum(hypot.(u, v))

        if max_component == 0
            return zeros(length(u)), zeros(length(v))
        end

        scale = target_length / max_component

        return u .* scale, v .* scale

    end


    # ========================================================
    # PLOT 1: Fictitious field in x-y plane
    # Components: Bx, By
    # ========================================================

    ax1 = Axis(fig[1, 1],
        xlabel = "x (m)",
        ylabel = "y (m)",
        title = "Fictitious field: x-y plane (z = 0)",
        aspect = DataAspect()
    )

    u_xy, v_xy = scaled_arrows(Bx_xy, By_xy)

    ar1 = arrows2d!(ax1,
        xs_xy,
        ys_xy,
        u_xy,
        v_xy,
        color = mag_xy,
        colormap = :plasma,
        colorrange = (0, max_B),
        tipwidth = 7, tiplength = 10, lengthscale = 1
    )


    # ========================================================
    # PLOT 2: Fictitious field in y-z plane
    # Components: By, Bz
    # ========================================================

    ax2 = Axis(fig[1, 2],
        xlabel = "y (m)",
        ylabel = "z (m)",
        title = "Fictitious field: y-z plane (x = 0)",
        aspect = DataAspect()
    )

    u_yz, v_yz = scaled_arrows(By_yz, Bz_yz)

    arrows2d!(ax2,
        ys_yz,
        zs_yz,
        u_yz,
        v_yz,
        color = mag_yz,
        colormap = :plasma,
        colorrange = (0, max_B),
        tipwidth = 7, tiplength = 10, lengthscale = 1
    )


    # ========================================================
    # PLOT 3: Fictitious field in z-x plane
    # Components: Bz, Bx
    # ========================================================

    ax3 = Axis(fig[1, 3],
        xlabel = "z (m)",
        ylabel = "x (m)",
        title = "Fictitious field: z-x plane (y = 0)",
        aspect = DataAspect()
    )

    u_zx, v_zx = scaled_arrows(Bz_zx, Bx_zx)

    arrows2d!(ax3,
        zs_zx,
        xs_zx,
        u_zx,
        v_zx,
        color = mag_zx,
        colormap = :plasma,
        colorrange = (0, max_B),
        tipwidth = 7, tiplength = 10, lengthscale = 1
    )


    # --------------------------------------------------------
    # Shared colour bar
    # --------------------------------------------------------

    Colorbar(fig[1, 4],
        ar1,
        label = "|B_fict,in-plane| (T)"
    )


    # --------------------------------------------------------
    # Display and save
    # --------------------------------------------------------

    display(fig)


    return fig

end


# ============================================================
# 7. Plot fictitious magnetic-field components along each axis
# ============================================================

function plot_fictitious_field_axes()

    # Resolve the grating instead of undersampling it over a millimetre-scale window.
    periods = 2π / abs(grating_wavevector(λ, θb))
    positions_m = range(-3periods, 3periods; length=601)
    positions_mm = 1e3 .* positions_m
    fields = [[total_B_fict([i == axis ? x : 0.0 for i in 1:3], lasers)[axis]
               for x in positions_m] for axis in 1:3]
    Bx_G, By_G, Bz_G = tesla_to_gauss.(fields)
    dBx_dx, dBy_dy, dBz_dz = [gradient_to_gauss_per_cm(diff(field) ./ diff(positions_m))
                              for field in fields]

    # Midpoints for plotting the numerical derivatives
    gradient_positions_mm = (positions_mm[1:end-1] .+
                             positions_mm[2:end]) ./ 2

    # Create combined figure: field on left, gradient on right
    fig = Figure(size=(1100, 900))

    axes = [
        ("x", Bx_G, dBx_dx),
        ("y", By_G, dBy_dy),
        ("z", Bz_G, dBz_dz)
    ]

    for (row, (axis_name, B, gradient)) in enumerate(axes)

        # Fictitious magnetic field
        ax_B = Axis(
            fig[row, 1],
            xlabel = "Position (mm)",
            ylabel = "B_fict,$axis_name (G)",
            title = "Fictitious field along $axis_name"
        )

        lines!(ax_B, positions_mm, B)

        # Gradient
        ax_grad = Axis(
            fig[row, 2],
            xlabel = "Position (mm)",
            ylabel = "dB_fict,$axis_name / d$(axis_name) (G/cm)",
            title = "Gradient along $axis_name"
        )

        lines!(ax_grad, gradient_positions_mm, gradient)

    end

    display(fig)
    return fig
end

if abspath(PROGRAM_FILE) == (@__FILE__)
    save(joinpath(@__DIR__, "fictitious_magnetic_field_slices.png"), plot_fictitious_field())
    save(joinpath(@__DIR__, "fictitious_field_axis_gradients.png"), plot_fictitious_field_axes())
end
