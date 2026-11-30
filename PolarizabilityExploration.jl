if !isdefined(@__MODULE__, :Atom)
    include(joinpath(@__DIR__, "Atom.jl"))
end
if !isdefined(@__MODULE__, :Polarizability)
    include(joinpath(@__DIR__, "Polarizability.jl"))
end

module PolarizabilityExploration

using Printf
using CairoMakie
using WignerSymbols
using ..Atom
using ..Polarizability
using ..OpticalPhysics

const peak_intensity = 10e-3  # W/m²
const c = C0

@enum PolarizabilityComponent begin
    POLARIZABILITY_SCALAR
    POLARIZABILITY_VECTOR
    POLARIZABILITY_TENSOR
end

const POLARIZABILITY_COMPONENTS = [POLARIZABILITY_SCALAR, POLARIZABILITY_VECTOR, POLARIZABILITY_TENSOR]
const wavelength_range = (1475, 1550) # nm
const frequency_step = 1e10 # Hz

const delta_f_cut = 1e1

const ground_state_3P1 = first(s for s in YB171.states
                                if s.manifold_id == 3 && s.two_f == 1 && s.two_mf == -1)
ground_states = [ground_state_3P1]
const q = -1  # +z optical spin with the polarization convention used here
const polarization_direction = 1.0
const line_D1, line_D2 = YB171.lines[4], YB171.lines[5]
const nu_D1, nu_D2 = line_D1.freq / (2π), line_D2.freq / (2π)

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
# Include coarse-to-fine samples around each hyperfine resonance. The broad
# wavelength grid alone can miss linewidth-scale structure entirely.
frequency_min, frequency_max = extrema(frequencies)
for line in (line_D1, line_D2)
    for (_, energy) in Polarizability._excited_flevels(YB171, line.to_manifold)
        center = line.freq / (2π) + energy - ground_state_3P1.energy
        push!(frequencies, center)
        for offset in 10.0 .^ range(3, 10; length=81), sign in (-1, 1)
            sample = center + sign * offset
            frequency_min <= sample <= frequency_max && push!(frequencies, sample)
        end
    end
end
sort!(unique!(frequencies))
wavelengths_nm = (c ./ frequencies) * 1e9

figures = Figure[]

for i in eachindex(POLARIZABILITY_COMPONENTS)
    local polarizabilities_per::Vector{Vector{Float64}} = []

    for ground_state in ground_states
        local polarizabilities = _calculate_polarizability(ground_state, frequencies, POLARIZABILITY_COMPONENTS[i])
        push!(polarizabilities_per, polarizabilities)
    end

    # Create figure
    local fig = Figure(size = (900, 500))

    local ax = Axis(
        fig[1, 1],
        xlabel = "Wavelength (nm)",
        ylabel = "Polarizability (10⁻³⁹ C² m²/J)",
        title = "¹⁷¹Yb ³P₁, F = 1/2 - $(POLARIZABILITY_COMPONENTS[i])",
        limits = (wavelength_range, (nothing, nothing))
    )

    colors = [:blue, :goldenrod, :green, :purple]
    for (i, polarizabilities) in enumerate(polarizabilities_per)
        lines!(
            ax,
            wavelengths_nm,
            polarizabilities .* 1e39,
            linewidth = 2,
            color = colors[i]
        )
    end
    push!(figures, fig)
end


# ============================================================
# Scattering rate: 3P1 -> 3D1 and 3P1 -> 3D2
# ============================================================

# Use the existing laser intensity
I = peak_intensity

function line_scattering(nu, intensity, state, line)
    total_decay = sum(other.decay_rate for other in YB171.lines if other.to_manifold == line.to_manifold)
    F, m = f_value(state), mf_value(state)
    total = 0.0
    for (Fp, energy) in Polarizability._excited_flevels(YB171, line.to_manifold)
        abs(m + q) <= Fp && abs(F - Fp) <= 1 <= F + Fp || continue
        dipole = reduced_dipole_hyperfine(YB171, line, F, Fp) *
                 Float64(wigner3j(Fp, 1, F, -m-q, q, m))
        rabi_squared = abs2(dipole) * 2intensity / (C0 * EPS0 * HBAR^2)
        delta = 2π * (nu + state.energy - energy) - line.freq
        total += scattering_rate(delta, total_decay, 2rabi_squared / total_decay^2)
    end
    return total
end

Gamma_sc_D1 = [line_scattering(nu, I, ground_state_3P1, line_D1) for nu in frequencies]
Gamma_sc_D2 = [line_scattering(nu, I, ground_state_3P1, line_D2) for nu in frequencies]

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

const gF_3P1 = hyperfine_lande(YB171, ground_state_3P1)

function calculate_B_fict(nu, intensity, state)
    av = vector_polarizability(YB171, state, 2π * nu; delta_f_cut)
    return fictitious_field(av, intensity, f_value(state),
                            hyperfine_lande(YB171, state), polarization_direction)
end

# Calculate fictitious field over the existing frequency range
B_fict_T = [
    calculate_B_fict(nu, I, ground_state_3P1)
    for nu in frequencies
]

# Convert Tesla to Gauss
B_fict_G = tesla_to_gauss(B_fict_T)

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

@printf("\nHyperfine Landé factor gF = %.6f\n", gF_3P1)
@printf("Peak absolute fictitious field: %.4e G\n", maximum(abs, filter(isfinite, B_fict_G)))

# ============================================================
# Ratio: Fictitious magnetic field / photon scattering rate
# ============================================================

# Field divided by each modeled rate, in G·s.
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

function chart_figures()
    return (
        "Scalar polarizability" => figures[1],
        "Vector polarizability" => figures[2],
        "Tensor polarizability" => figures[3],
        "Photon scattering rate" => fig_scattering,
        "Fictitious magnetic field" => fig_B,
        "Field divided by scattering rate" => fig_ratio,
    )
end

end # module PolarizabilityExploration

if abspath(PROGRAM_FILE) == (@__FILE__) || isinteractive()
    import GLMakie
    GLMakie.activate!()
    screens = [
        display(GLMakie.Screen(; title), figure)
        for (title, figure) in PolarizabilityExploration.chart_figures()
    ]
    isinteractive() || foreach(wait, screens)
end
