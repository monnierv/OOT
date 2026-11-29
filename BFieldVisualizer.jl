using QuantumToolbox
using Random
using CairoMakie
using Statistics
using LinearAlgebra

using ..Atom
using ..Polarizability


# ============================================================
# 1. Physical and laser parameters
# ============================================================

const μB = 9.2740100783e-24
const h  = 6.62607015e-34

# Illustrative parameters
const αv = 5.0e-36
const gF = 1.0
const F  = 0.5

const P  = 10.0e-3
const σ  = 0.001
const I0 = P / (π * σ^2)

const c  = 299792458.0
const ε0 = 8.8541878128e-12

# Optical parameters
const λ = 399e-9                 # Example wavelength (m)
const k = 2π / λ

# Full beam crossing angle
 const θb = 0.01#pi/4#pi/2#deg2rad(-)

# Angle appearing in the polarization projection factor
const θ = 0


# ============================================================
# 2. Define the six axial laser beams
# ============================================================

struct Laser
    direction::Vector{Float64}
    helicity::Float64
    intensity::Float64
end

# Convention:
# helicity = +1: i(ε* × ε) points along propagation
# helicity = -1: i(ε* × ε) points opposite propagation

laser1 = Laser([ 1.0,  0.0,  0.0],  1.0, I0)
laser2 = Laser([-1.0,  0.0,  0.0], -1.0, I0)

laser3 = Laser([ 0.0,  1.0,  0.0],  1.0, I0)
laser4 = Laser([ 0.0, -1.0,  0.0], -1.0, I0)

laser5 = Laser([ 0.0,  0.0,  1.0],  -1.0, I0)
laser6 = Laser([ 0.0,  0.0, -1.0],  1.0, I0)

lasers = [laser1, laser2, laser3, laser4, laser5, laser6]


# ============================================================
# 3. Calculate local laser intensity
# ============================================================

function laser_intensity(pos, laser)

    k = laser.direction / norm(laser.direction)

    # Distance perpendicular to propagation direction
    d = norm(pos - dot(pos, k) * k)

    return laser.intensity * exp(-d^2 / (2 * σ^2))

end


# ============================================================
# 4. Calculate fictitious magnetic field
#    Interference-generated sine grating
# ============================================================

function B_fict(pos, laser1, laser2, axis)

    coordinate = pos[axis]

    I1 = laser_intensity(pos, laser1)
    I2 = laser_intensity(pos, laser2)

    amplitude = (αv / (gF * μB)) *
                (sqrt(I1 * I2) / (c * ε0)) *
                cos(θ / 2)

    q = 2k * sin(θb)

    B_component = amplitude * sin(q * coordinate)

    B = zeros(3)
    B[axis] = B_component

    return B
end


# ============================================================
# 5. Calculate total fictitious magnetic field
# ============================================================

function total_B_fict(pos, lasers)

    B_total = zeros(3)

    # x-directed grating: beams 1 and 2
    B_x = B_fict(pos, lasers[1], lasers[2], 1)
    B_total .+= B_x

    # y-directed grating: beams 3 and 4
    B_y = B_fict(pos, lasers[3], lasers[4], 2)
    B_total .+= B_y

    # z-directed grating: beams 5 and 6
    B_z = B_fict(pos, lasers[5], lasers[6], 3)
    B_total .+= B_z

    return B_total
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

    x_range = range(-2σ, 2σ, length = 21)
    y_range = range(-2σ, 2σ, length = 21)
    z_range = range(-2σ, 2σ, length = 21)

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

    ar1 = arrows!(ax1,
        xs_xy,
        ys_xy,
        u_xy,
        v_xy,
        color = mag_xy,
        colormap = :plasma,
        colorrange = (0, max_B),
        arrowsize = 12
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

    arrows!(ax2,
        ys_yz,
        zs_yz,
        u_yz,
        v_yz,
        color = mag_yz,
        colormap = :plasma,
        colorrange = (0, max_B),
        arrowsize = 12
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

    arrows!(ax3,
        zs_zx,
        xs_zx,
        u_zx,
        v_zx,
        color = mag_zx,
        colormap = :plasma,
        colorrange = (0, max_B),
        arrowsize = 12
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

    save("fictitious_magnetic_field_slices.png", fig)

    return fig

end


# ============================================================
# 7. Plot fictitious magnetic-field components along each axis
# ============================================================

function plot_fictitious_field_axes()

    positions_mm = range(-5.0, 5.0, length=500)
    positions_m = positions_mm .* 1e-3

    Bx_G = zeros(length(positions_m))
    By_G = zeros(length(positions_m))
    Bz_G = zeros(length(positions_m))

    # Calculate the fictitious-field components along each axis
    for (i, coordinate) in enumerate(positions_m)

        pos_x = [coordinate, 0.0, 0.0]
        Bx_G[i] = total_B_fict(pos_x, lasers)[1] * 1e4

        pos_y = [0.0, coordinate, 0.0]
        By_G[i] = total_B_fict(pos_y, lasers)[2] * 1e4

        pos_z = [0.0, 0.0, coordinate]
        Bz_G[i] = total_B_fict(pos_z, lasers)[3] * 1e4

    end

    # Calculate derivatives.
    # Positions are converted from mm to cm, so the result is G/cm.
    positions_cm = positions_mm ./ 10

    dBx_dx = diff(Bx_G) ./ diff(positions_cm)
    dBy_dy = diff(By_G) ./ diff(positions_cm)
    dBz_dz = diff(Bz_G) ./ diff(positions_cm)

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

end

plot_fictitious_field_axes()

# Generate plots
plot_fictitious_field_axes()


# ============================================================
# 8. Generate all plots
# ============================================================

fig1 = plot_fictitious_field()

fig2 = plot_fictitious_field_axes()


# ============================================================
# 9. Completion message
# ============================================================

println("All magnetic field plots have been generated successfully.")

println("Saved files:")
println("1. fictitious_magnetic_field_slices.png")
println("2. quadrupole_magnetic_field.png")