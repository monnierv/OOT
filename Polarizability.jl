if !isdefined(@__MODULE__, :OpticalPhysics)
    include(joinpath(@__DIR__, "OpticalPhysics.jl"))
end

module Polarizability

using WignerSymbols
using LinearAlgebra
using ..Atom
using ..OpticalPhysics

export Beam, reduced_dipole_fine, reduced_dipole_hyperfine
export scalar_polarizability, vector_polarizability, tensor_polarizability
export light_shift, light_shift_vector, simple_light_shift, hyperfine_lande
export beam_stark_energy, beam_fictitious_field

# -----------------------------------------------------------------------------
# Declarative beam description
# -----------------------------------------------------------------------------

"""
    Beam(; intensity, wavelength=nothing, frequency=nothing, gamma=0.0, theta=0.0)

A monochromatic beam producing an AC-Stark shift. `intensity` is in W/m².
Provide exactly one of `wavelength` (m) or `frequency` (Hz, ordinary). `gamma`
is the polarization ellipticity angle and `theta` the angle between the
quantization axis and the polarization (both rad) -- these feed the vector and
tensor angular factors (parametric form of the Python light-shift wrappers).
"""
struct Beam
    intensity :: Float64   # W/m²
    frequency :: Float64   # Hz (ordinary); om_beam = 2pi*frequency
    gamma     :: Float64   # polarization ellipticity angle, rad
    theta     :: Float64   # quantization-axis vs polarization angle, rad
end

function Beam(; intensity::Real,
               wavelength = nothing,
               frequency  = nothing,
               gamma::Real = 0.0,
               theta::Real = 0.0)
    (wavelength === nothing) == (frequency === nothing) &&
        error("Beam: provide exactly one of `wavelength` or `frequency`.")
    f = frequency === nothing ? C0 / float(wavelength) : float(frequency)
    return Beam(float(intensity), f, float(gamma), float(theta))
end

# -----------------------------------------------------------------------------
# Internal helpers
# -----------------------------------------------------------------------------

# (-1)^n for an integer-valued argument n (may arrive as a half-integer sum that
# is in fact integer; we round defensively).
_phase(n) = iseven(round(Int, n)) ? 1.0 : -1.0

# Lookup an AtomicManifold by id.
function _manifold(atom::AtomData, id::Integer)
    for m in atom.manifolds
        m.id == id && return m
    end
    error("Polarizability: manifold id $id not found.")
end

# Distinct excited F levels of a manifold and their precomputed hyperfine shift
# (Hz), read straight from the substates Atom.jl already built. Returns Vector of
# (F2::Rational, e_hfs::Float64).
function _excited_flevels(atom::AtomData, manifold_id::Integer)
    seen = Dict{Int8,Float64}()
    for s in atom.states
        s.manifold_id == manifold_id && (seen[s.two_f] = s.energy)
    end
    return [(two_f // 2, e) for (two_f, e) in seen]
end

"""Standard Wigner–Eckart reduced matrix element in C·m, using a partial Einstein A."""
function reduced_dipole_fine(atom::AtomData, line::AtomicLine)
    lower = _manifold(atom, line.from_manifold)
    upper = _manifold(atom, line.to_manifold)
    J, Jp = j_value(lower), j_value(upper)
    Atom.e1_allowed(lower, upper) || return 0.0
    return sqrt(line.decay_rate * 3π * EPS0 * HBAR * C0^3 * (2Jp + 1) / line.freq^3)
end

"""Standard hyperfine reduced matrix element <F′||d||F> in C·m."""
function reduced_dipole_hyperfine(atom::AtomData, line::AtomicLine, F, Fp)
    J = j_value(_manifold(atom, line.from_manifold))
    Jp = j_value(_manifold(atom, line.to_manifold))
    I = atom.two_i // 2
    abs(F - Fp) <= 1 <= F + Fp || return 0.0
    d = reduced_dipole_fine(atom, line)
    iszero(d) && return 0.0
    return d * _phase(Jp + I + F + 1) * sqrt((2F + 1) * (2Fp + 1)) *
           Float64(wigner6j(Jp, Fp, I, F, J, 1))
end

function component_strength(F, Fp, q, d2)
    abs(F + q) <= Fp || return 0.0
    return d2 * abs2(Float64(wigner3j(Fp, 1, F, -F-q, q, F)))
end

# Reconstruct irreducible coefficients from the stretched-state shifts.
# ε ∝ x + iy drives Δm=+1, and has i(ε*×ε)=-z.
function polarizabilities(atom, state, omega; delta_f_cut=0.0)
    isfinite(omega) && omega >= 0 && isfinite(delta_f_cut) && delta_f_cut >= 0 ||
        throw(ArgumentError("require nonnegative finite frequency and cutoff"))
    F = f_value(state)
    scalar, vector, tensor = 0.0, 0.0, 0.0
    for line in atom.lines
        upward = line.from_manifold == state.manifold_id
        downward = line.to_manifold == state.manifold_id
        upward || downward || continue
        partner = upward ? line.to_manifold : line.from_manifold
        total_decay = sum(other.decay_rate for other in atom.lines
                          if other.to_manifold == line.to_manifold)
        for (Fp, energy) in _excited_flevels(atom, partner)
            d = upward ? reduced_dipole_hyperfine(atom, line, F, Fp) :
                         reduced_dipole_hyperfine(atom, line, Fp, F)
            d2 = abs2(d)
            iszero(d2) && continue
            transition = (upward ? line.freq : -line.freq) + 2π * (energy - state.energy)
            # Mask the whole evaluation rather than quietly deleting a resonant line.
            abs(abs(transition) - omega) <= max(2π * delta_f_cut, total_decay) &&
                return (NaN, NaN, NaN)
            denominator = HBAR * (transition - omega) * (transition + omega)
            even = 2transition / denominator
            contribution = even * d2 / (3 * (2F + 1))
            scalar += contribution
            if F >= 1/2
                minus = component_strength(F, Fp, -1, d2)
                plus = component_strength(F, Fp, 1, d2)
                vector += (minus - plus) * 2omega / denominator
            end
            if F >= 1
                tensor += even * component_strength(F, Fp, 0, d2) - contribution
            end
        end
    end
    return scalar, F == 0 ? 0.0 : vector, F < 1 ? 0.0 : tensor
end

"""Dynamic scalar polarizability in SI (C² m²/J). The input frequency is rad/s."""
scalar_polarizability(atom, state, omega; kwargs...) = polarizabilities(atom, state, omega; kwargs...)[1]

"""SI vector polarizability with the Stark factor (mF/2F) i(ε*×ε)·b."""
vector_polarizability(atom, state, omega; kwargs...) =
    f_value(state) == 0 ? 0.0 : polarizabilities(atom, state, omega; kwargs...)[2]

"""SI tensor polarizability normalized to a stretched state with π light."""
tensor_polarizability(atom, state, omega; kwargs...) =
    f_value(state) < 1 ? 0.0 : polarizabilities(atom, state, omega; kwargs...)[3]

"""Hyperfine Landé factor for H_Z = +gF μB F·B/ħ."""
function hyperfine_lande(atom, state; nuclear_moment=atom.name == "Yb-171" ? 0.49367 :
                                                        atom.name == "Rb-87" ? 2.751 : 0.0)
    F, J, I = f_value(state), j_value(state), atom.two_i / 2
    F == 0 && return 0.0
    if atom.name == "Yb-171" && J == 0
        # Neutral-atom ¹S₀ nuclear g and ³P₀ clock differential, in the
        # +g_F μB mF B convention (doi:10.1088/1674-1056/aca14e).
        nuclear = -nuclear_moment * MU_N / (I * MU_B)
        return state.manifold_id == 2 ? nuclear - 199.49 * HPLANCK / (1e-4 * MU_B) : nuclear
    end
    f2, j2, i2 = F*(F+1), J*(J+1), I*(I+1)
    nuclear = I == 0 ? 0.0 : -nuclear_moment * MU_N / (I * MU_B)
    return (state.gJ * (f2 + j2 - i2) + nuclear * (f2 + i2 - j2)) / (2 * f2)
end

"""Diagonal Stark energy at a position for independently summed Gaussian beams."""
function beam_stark_energy(atom, state, beams, position, axis; delta_f_cut=0.0)
    b = normalize(collect(axis))
    return sum(beams; init=0.0) do beam
        intensity, _ = gaussian_intensity_gradient(beam, position)
        as, av, at = polarizabilities(atom, state, 2π * C0 / beam.wavelength; delta_f_cut)
        stark_energy(as, av, at, intensity, f_value(state), mf_value(state),
                     dot(optical_spin(beam.polarization), b), abs2(dot(b, beam.polarization)))
    end
end

"""Equivalent field for independently summed beams; nothing if gF F is zero."""
function beam_fictitious_field(atom, state, beams, position; delta_f_cut=0.0)
    F, gF = f_value(state), hyperfine_lande(atom, state)
    (iszero(F) || iszero(gF)) && return nothing
    field = zeros(3)
    for beam in beams
        intensity, _ = gaussian_intensity_gradient(beam, position)
        av = vector_polarizability(atom, state, 2π * C0 / beam.wavelength; delta_f_cut)
        field .+= fictitious_field(av, intensity, F, gF, optical_spin(beam.polarization))
    end
    return field
end

"""
    light_shift(atom, state, beam; scalar_override=nothing, delta_f_cut=0.0) -> Float64

Total AC-Stark shift (rad/s) of `state` in `beam`, summing scalar + vector +
tensor contributions. Angular factors use the parametric polarization form:

    vector:  sin(2gamma) * mF/(2F)
    tensor:  [(3mF^2-F(F+1))/(F(2F-1))] * (3*cos^2(theta)-1)/2

`scalar_override` (SI polarizability, C^2*m^2*J^-1) replaces the computed scalar
polarizability when given -- used for measured tweezer values.
"""
function light_shift(atom::AtomData, state::AtomicState, beam::Beam;
                     scalar_override = nothing, delta_f_cut::Real = 0.0)
    om_beam = 2pi * beam.frequency
    F1  = f_value(state)
    mF1 = mf_value(state)

    as, av, at = polarizabilities(atom, state, om_beam; delta_f_cut)
    as = isnothing(scalar_override) ? as : scalar_override
    return stark_energy(as, av, at, beam.intensity, F1, mF1,
                        sin(2beam.gamma), cos(beam.theta)^2) / HBAR
end

"""
    light_shift_vector(atom, beam; overrides=Dict(), delta_f_cut=0.0) -> Vector{Float64}

Per-substate light shift (rad/s), indexed like `atom.states`, ready to add onto
`Couplings.bare_energies`. `overrides::Dict{Int32,Float64}` maps `manifold_id =>
measured scalar polarizability in ATOMIC UNITS`; those manifolds use the measured
value (converted to SI) for the scalar term, with vector/tensor still computed.

To obtain the constant "shift per unit intensity" diagonal that Drive wraps into
a noisy QobjEvo term, call with `beam.intensity == 1.0`.
"""
function light_shift_vector(atom::AtomData, beam::Beam;
                            overrides::AbstractDict = Dict{Int32,Float64}(),
                            delta_f_cut::Real = 0.0)
    shifts = Vector{Float64}(undef, length(atom.states))
    for (i, s) in enumerate(atom.states)
        ov = get(overrides, s.manifold_id, nothing)
        scalar_override = ov === nothing ? nothing : ov * AU_POLARIZABILITY
        shifts[i] = light_shift(atom, s, beam; scalar_override, delta_f_cut)
    end
    return shifts
end

"""
    simple_light_shift(Om, Del) -> Float64

Two-level off-resonant AC-Stark shift (rad/s), port of `simple_light_shift`:
Om^2/(4Del) for the ground state, with Del = ωlaser − ωatom. Om and Del are angular (rad/s); the Python hbar prefactor
is dropped so the result is already a frequency.
"""
simple_light_shift(Om::Real, Del::Real) = iszero(Del) ? throw(DomainError(Del, "off-resonant formula at resonance")) : Om^2 / (4 * Del)

end # module Polarizability