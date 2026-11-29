using LinearAlgebra
using Statistics
using Printf
using Random
using CairoMakie

using ..Atom
using ..Polarizability

peak_intensity = 10e-3  # W/m^2
const laser_nu = 3e14  # Hz
const c = 299792458  # m/s
const h = 6.62607015e-34 # Js

@enum PolarizabilityComponent begin
    POLARIZABILITY_SCALAR
    POLARIZABILITY_VECTOR
    POLARIZABILITY_TENSOR
end

const POLARIZABILITY_COMPONENTS = [POLARIZABILITY_SCALAR, POLARIZABILITY_VECTOR]
# const wavelength_range = (c/5.909043293307856e14*1e9-0.001, c/5.909043293307856e14*1e9+0.001)  # nm
const wavelength_range = (1475, 1550) # nm
const frequency_step = 1e10
const marked_transition_wavelengths = [555.8]
const y_bounds_scalar = (-1e-38, 1e-38)
const y_bounds_vector = (-1e-37, 1e-37)
const y_bounds_tensor = (-1e-38, 1e-38)
const x_ticks = (
    [1475, 1500, 1525, 1550],
    ["1475", "1500", "1525", "1550"]
    # [507.3445, 507.345, 507.3455, 507.346],
    # ["507.3445", "507.3450", "507.3455", "507.3460"]
)

const delta_f_cut = 1e1

ground_state_1S0 = Atom.AtomicState( #1S0, mF = -1/2
    1,      # id
    1,      # manifold_id
    0,      # two_s
    0,      # l
    0,      # two_j
    1,      # two_f
    -1,     # two_mf
    0.0,    # gJ = 1 + 0/0 for J = 0, so use hJ = 0, I believe
    0.0,    # A_hfs = 0, I think, since J = 0
    0.0     # Reference energy
)

ground_state_3P0 = Atom.AtomicState(
    2,      # id
    2,      # manifold_id
    2,      # two_s = 2S = 2
    1,      # l = 1
    0,      # two_j = 2J = 0
    1,      # two_f = 2F = 1 (F = 1/2)
    -1,     # two_mf = 2mF = -1 (mF = -1/2)
    1.49282,# gJ (from reference)
    3.957833e9,# A_hfs
    -3.957833e9# Ref E, using A_hfs/2*K, K = F(F+1) - I(I+1) - J(J+1) = 1/2(1/2+1) - 1/2(1/2+1) - 0(0+1) = 3/4 - 3/4 - 0 = 0, so E = A_hfs/2 * K = 3.957833e9 / 2 * 0 = 0
)

ground_state_3P1 = Atom.AtomicState(
    3,      # id
    3,      # manifold_id
    2,      # two_s = 2S = 2
    1,      # l = 1
    2,      # two_j = 2J = 2
    1,      # two_f = 2F = 1 (F = 1/2)
    -1,     # two_mf = 2mF = -1 (mF = -1/2)
    1.49282,# gJ (from reference)
    3.957833e9,# A_hfs
    -3.957833e9# Ref E, using A_hfs/2*K, K = F(F+1) - I(I+1) - J(J+1) = 1/2(1/2+1) - 1/2(1/2+1) - 1(1+1) = 3/4 - 3/4 - 2 = -2, so E = A_hfs/2 * K = 3.957833e9 / 2 * (-2) = -3.957833e9
)

ground_state_3P2 = Atom.AtomicState(
    4,      # id
    4,      # manifold_id
    2,      # two_s = 2S = 2
    1,      # l = 1
    4,      # two_j = 2J = 4
    1,      # two_f = 2F = 1 (F = 1/2)
    -1,     # two_mf = 2mF = -1 (mF = -1/2)
    1.49282,# gJ (from reference)
    3.957833e9,# A_hfs
    -3.957833e9# Ref E, using A_hfs/2*K, K = F(F+1) - I(I+1) - J(J+1) = 1/2(1/2+1) - 1/2(1/2+1) - 2(2+1) = 3/4 - 3/4 - 6 = -6, so E = A_hfs/2 * K = 3.957833e9 / 2 * (-6) = -1.18735e10
)

ground_states = [ground_state_3P1]

function _calculate_polarizability(ground_state, frequencies, polarizability_component::PolarizabilityComponent)
    polarizabilities = Float64[]

    for nu in frequencies
        om_beam::Real = 2pi * nu

        a = 0.0
        
        if polarizability_component == POLARIZABILITY_SCALAR
            a = Polarizability.scalar_polarizability(
                Atom.YB171,
                ground_state,
                om_beam;
                delta_f_cut = delta_f_cut
            )
        end
        if polarizability_component == POLARIZABILITY_VECTOR
            a = Polarizability.vector_polarizability(
                Atom.YB171,
                ground_state,
                om_beam;
                delta_f_cut = delta_f_cut
            )
        end
        if polarizability_component == POLARIZABILITY_TENSOR
            a = Polarizability.tensor_polarizability(
                Atom.YB171,
                ground_state,
                om_beam;
                delta_f_cut = delta_f_cut
            )
        end
        push!(polarizabilities, a)
    end

    return polarizabilities
end

frequencies = collect(
    c / (wavelength_range[2] * 1e-9):frequency_step:
    c / (wavelength_range[1] * 1e-9)
)
wavelengths_nm = (c ./ frequencies) * 1e9

figures = []

for i in eachindex(POLARIZABILITY_COMPONENTS)
    local polarizabilities_per::Vector{Vector{Float64}} = []

    for ground_state in ground_states
        local polarizabilities = _calculate_polarizability(ground_state, frequencies, POLARIZABILITY_COMPONENTS[i])
        push!(polarizabilities_per, polarizabilities)
    end

    # Create figure
    local fig = Figure(size = (900, 500))

    local limits = (0, 0)
    if POLARIZABILITY_COMPONENTS[i] == POLARIZABILITY_SCALAR
        limits = y_bounds_scalar
    elseif POLARIZABILITY_COMPONENTS[i] == POLARIZABILITY_VECTOR
        limits = y_bounds_vector
    elseif POLARIZABILITY_COMPONENTS[i] == POLARIZABILITY_TENSOR
        limits = y_bounds_tensor
    end

    local ax = Axis(
        fig[1, 1],
        xlabel = "Wavelength (nm)",
        ylabel = "Polarizability (m³)",
        title = "Polarizability of 171Yb Ground State - $(POLARIZABILITY_COMPONENTS[i])",
        xscale = log10,
        xticks = x_ticks,
        limits = (wavelength_range, limits)
    )

    colors = [:blue, :goldenrod, :green, :purple]
    for (i, polarizabilities) in enumerate(polarizabilities_per)
        lines!(
            ax,
            wavelengths_nm,
            polarizabilities,
            linewidth = 2,
            color = colors[i]
        )
    end

    vlines!(ax, marked_transition_wavelengths, color = :red, linestyle = :dash, linewidth = 2)

    

    push!(figures, fig)
end

display.(figures);


# ============================================================
# Scattering rate: 3P1 -> 3D1 and 3P1 -> 3D2
# ============================================================

# Use the existing laser intensity
I = peak_intensity

# Physical constants
const h_planck = 6.62607015e-34

# Natural decay rates (rad/s)
const Gamma_D1 = Atom.YB171.lines[4].decay_rate
const Gamma_D2 = Atom.YB171.lines[5].decay_rate

# Transition resonance frequencies
const nu_D1 = Atom.YB171.lines[4].freq/(2 * pi)
const nu_D2 = Atom.YB171.lines[5].freq/(2 * pi)

# Transition wavelengths
const lambda_D1 = c / nu_D1
const lambda_D2 = c / nu_D2

# Approximate two-level saturation intensities.
# Assumes idealized closed electric-dipole transitions.
const Isat_D1 = pi * h_planck * c * Gamma_D1 / (3 * lambda_D1^3)
const Isat_D2 = pi * h_planck * c * Gamma_D2 / (3 * lambda_D2^3)

# Saturation parameters
const S0_D1 = I / Isat_D1
const S0_D2 = I / Isat_D2

# Scattering-rate calculation
function scattering_rate(nu, nu0, Gamma, S0)
    Delta = 2pi * (nu - nu0)

    return (Gamma / 2) *
           S0 / (1 + S0 + (2Delta / Gamma)^2)
end

# Calculate scattering rates over the existing frequency range
Gamma_sc_D1 = [
    scattering_rate(nu, nu_D1, Gamma_D1, S0_D1)
    for nu in frequencies
]

Gamma_sc_D2 = [
    scattering_rate(nu, nu_D2, Gamma_D2, S0_D2)
    for nu in frequencies
]

# ============================================================
# Plot scattering rates
# ============================================================

fig_scattering = Figure(size = (1000, 600))

ax = Axis(
    fig_scattering[1, 1],
    xlabel = "Wavelength (nm)",
    ylabel = "Scattering Rate (s⁻¹)",
    title = "Photon Scattering Rate: 171Yb 3P1 → 3D1 and 3D2",
    xscale = identity
)

lines!(
    ax,
    (c ./ frequencies) .* 1e9,
    Gamma_sc_D1,
    linewidth = 3,
    color = :blue,
    label = "3P1 → 3D1 (1539 nm)"
)

lines!(
    ax,
    (c ./ frequencies) .* 1e9,
    Gamma_sc_D2,
    linewidth = 3,
    color = :red,
    label = "3P1 → 3D2 (1480 nm)"
)

axislegend(ax, position = :rt)

vlines!(
    ax,
    (c ./ [nu_D1, nu_D2]) .* 1e9,
    color = [:blue, :red],
    linestyle = :dash,
    linewidth = 1.5
)

display(fig_scattering)

# Print transition parameters
@printf("3P1 -> 3D1:\n")
@printf("  Resonance frequency:  %.6f THz\n", nu_D1 / 1e12)
@printf("  Natural linewidth:    %.4e rad/s\n", Gamma_D1)
@printf("  Saturation intensity: %.4e W/m²\n", Isat_D1)
@printf("  Saturation parameter: %.4e\n\n", S0_D1)

@printf("3P1 -> 3D2:\n")
@printf("  Resonance frequency:  %.6f THz\n", nu_D2 / 1e12)
@printf("  Natural linewidth:    %.4e rad/s\n", Gamma_D2)
@printf("  Saturation intensity: %.4e W/m²\n", Isat_D2)
@printf("  Saturation parameter: %.4e\n", S0_D2)


# ============================================================
# Fictitious magnetic field
# ============================================================

const mu_B = 9.2740100783e-24  # Bohr magneton (J/T)

# Yb-171 nuclear spin and 3P1 electronic angular momentum
const I_nuclear = 0.5
const J_3P1 = 1.0
const F_3P1 = 0.5
const gJ_3P1 = ground_state_3P1.gJ

# Hyperfine Landé factor, neglecting the nuclear contribution
const gF_3P1 = gJ_3P1 * (
    F_3P1 * (F_3P1 + 1) +
    J_3P1 * (J_3P1 + 1) -
    I_nuclear * (I_nuclear + 1)
) / (2 * F_3P1 * (F_3P1 + 1))

# Polarization factor:
# For pure circular polarization, its magnitude is 1.
# For linear polarization, it is 0.
# Choose the sign according to the helicity convention.
const polarization_direction = 1.0

# Calculate fictitious magnetic field at a given frequency
function calculate_B_fict(nu, intensity, ground_state)

    alpha_v = Polarizability.vector_polarizability(
        Atom.YB171,
        ground_state,
        2pi * nu;
        delta_f_cut = delta_f_cut
    )

    F = ground_state.two_f / 2

    B_field = (
        alpha_v * intensity * polarization_direction /
        (4 * mu_B * gF_3P1 * F)
    )

    return B_field
end

# Calculate fictitious field over the existing frequency range
B_fict_T = [
    calculate_B_fict(nu, I, ground_state_3P1)
    for nu in frequencies
]

# Convert Tesla to Gauss
B_fict_G = B_fict_T .* 1e4

# ============================================================
# Plot fictitious magnetic field
# ============================================================

fig_B = Figure(size = (1000, 600))

ax_B = Axis(
    fig_B[1, 1],
    xlabel = "Wavelength (nm)",
    ylabel = "Fictitious Magnetic Field (G)",
    title = "Optically Induced Fictitious Magnetic Field in 171Yb"
)

lines!(
    ax_B,
    (c ./ frequencies) .* 1e9,
    B_fict_G,
    linewidth = 3,
    color = :green,
    label = "Fictitious magnetic field"
)

vlines!(
    ax_B,
    (c ./ [nu_D1, nu_D2]) .* 1e9,
    color = [:red, :blue],
    linestyle = :dash,
    linewidth = 1.5
)

axislegend(ax_B, position = :rt)

display(fig_B)

@printf("\nHyperfine Landé factor gF = %.6f\n", gF_3P1)
@printf("Peak absolute fictitious field: %.4e G\n", maximum(abs.(B_fict_G)))

# ============================================================
# Ratio: Fictitious magnetic field / photon scattering rate
# ============================================================

# Calculate ratios (G per scattering event)
ratio_D1 = abs.(B_fict_G) ./ Gamma_sc_D1
ratio_D2 = abs.(B_fict_G) ./ Gamma_sc_D2

# Avoid invalid values if scattering rates are zero or underflow
ratio_D1[.!isfinite.(ratio_D1)] .= NaN
ratio_D2[.!isfinite.(ratio_D2)] .= NaN

# ============================================================
# Plot ratio
# ============================================================

fig_ratio = Figure(size = (1000, 600))

ax_ratio = Axis(
    fig_ratio[1, 1],
    xlabel = "Wavelength (nm)",
    ylabel = "Fictitious Field / Scattering Rate (G·s)",
    title = "Fictitious Magnetic Field per Scattered Photon in 171Yb"
)

lines!(
    ax_ratio,
    (c ./ frequencies) .* 1e9,
    ratio_D1,
    linewidth = 3,
    color = :blue,
    label = "3P1 → 3D1"
)

lines!(
    ax_ratio,
    (c ./ frequencies) .* 1e9,
    ratio_D2,
    linewidth = 3,
    color = :red,
    label = "3P1 → 3D2"
)

vlines!(
    ax_ratio,
    (c ./ [nu_D1, nu_D2]) .* 1e9,
    color = [:red, :blue],
    linestyle = :dash,
    linewidth = 1.5
)

axislegend(ax_ratio, position = :rt)

display(fig_ratio)