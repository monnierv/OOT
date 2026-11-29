module Polarizability

# =============================================================================
# Polarizability.jl  --  PRECOMPUTE layer (no QuantumToolbox, no time, no noise).
#
# AC-Stark / light shifts. Faithful port of the older Python `Polarzability`
# class (lib/atom.py) and the reduced-dipole helpers (lib/dipole_matrix_elements.py),
# reusing the static atom data from Atom.jl.
#
# Like Couplings.jl, everything here is a constant precompute: the per-substate
# light shift PER UNIT INTENSITY is a function of the atom + beam only. Intensity
# (and its noise) is a per-shot scalar manufactured by Noise.jl and applied at
# solve time in Drive.jl -- it never enters an operator here. A light shift is
# linear in intensity, so `light_shift_vector` at unit intensity is exactly the
# constant diagonal that Drive wraps into a QobjEvo whose coefficient carries the
# (noisy) intensity.
#
# UNITS (verified against the Python reference):
#   * `AtomicLine.freq` is ANGULAR om = 2pic/lambda (rad/s) -- used directly.
#   * `AtomicState.energy` (hyperfine shift) is ORDINARY Hz -- multiply by 2pi to
#     turn it into an angular contribution to the transition frequency.
#   * Beam intensity is in W/cm^2 (Python `unit_convert = 1/h * 100^2`); `Beam.frequency`
#     is ordinary Hz, so the beam angular frequency is 2pi*frequency.
#   * Returned light shifts are in rad/s, matching `Couplings.bare_energies`.
#
# Load order: include after Couplings.jl, before Drive.jl, so `..Atom` resolves.
# =============================================================================

using WignerSymbols
using ..Atom

export Beam
export reduced_dipole_fine, reduced_dipole_hyperfine
export scalar_polarizability, vector_polarizability, tensor_polarizability
export light_shift, light_shift_vector, simple_light_shift

# -----------------------------------------------------------------------------
# Physical constants (CODATA 2018, SI). Kept inline to keep this layer pure Julia.
# -----------------------------------------------------------------------------
const C0      = 2.99792458e8          # speed of light, m/s
const EPS0    = 8.8541878128e-12      # vacuum permittivity, F/m
const HBAR    = 1.054571817e-34       # reduced Planck, J*s
const HPLANCK = 6.62607015e-34        # Planck, J*s
# atomic unit of electric polarizability = 4*pi*eps0*a0^3, C^2*m^2*J^-1
const AU_POLARIZABILITY = 1.64877727436e-41

# Convert SI polarizability * intensity[W/cm^2] / (2*c*eps0) into angular Hz.
const UNIT_CONVERT = 1.0 / HPLANCK * 100.0^2

# -----------------------------------------------------------------------------
# Declarative beam description
# -----------------------------------------------------------------------------

"""
    Beam(; intensity, wavelength=nothing, frequency=nothing, gamma=0.0, theta=0.0)

A monochromatic beam producing an AC-Stark shift. `intensity` is in W/cm^2.
Provide exactly one of `wavelength` (m) or `frequency` (Hz, ordinary). `gamma`
is the polarization ellipticity angle and `theta` the angle between the
quantization axis and the polarization (both rad) -- these feed the vector and
tensor angular factors (parametric form of the Python light-shift wrappers).
"""
struct Beam
    intensity :: Float64   # W/cm^2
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

# -----------------------------------------------------------------------------
# Reduced dipole matrix elements (port of dipole_matrix_elements.py)
# -----------------------------------------------------------------------------

"""
    reduced_dipole_fine(atom, line) -> Float64

Fine-structure reduced dipole element |<J'||d||J>| (SI, C*m) from the recorded
line linewidth, port of `getReducedDipoleMatrixElement_fine`:

    sqrt(Gam * 3*pi*eps0*hbar*c^3 * (2J'+1)/(2J+1) / om^3),   om = line.freq (already angular).

J from `from_manifold` (ground), J' from `to_manifold` (excited).
"""
function reduced_dipole_fine(atom::AtomData, line::AtomicLine)
    J1 = j_value(_manifold(atom, line.from_manifold))   # ground J
    J2 = j_value(_manifold(atom, line.to_manifold))     # excited J'
    om  = line.freq
    A  = 3pi * EPS0 * HBAR * C0^3
    B  = (2J2 + 1) / (2J1 + 1)
    return sqrt(line.decay_rate * A * B / om^3)
end

"""
    reduced_dipole_hyperfine(atom, line, f1, f2) -> Float64

Hyperfine reduced element <F'||d||F>, port of
`getReducedDipoleMatrixElement_hyperfine`:

    RDME_fine * (-1)^(F'+J+I+1) * sqrt((2J+1)(2F'+1)) * {J J' 1; F' F I}.
"""
function reduced_dipole_hyperfine(atom::AtomData, line::AtomicLine, f1, f2)
    J1 = j_value(_manifold(atom, line.from_manifold))
    J2 = j_value(_manifold(atom, line.to_manifold))
    I  = atom.two_i // 2
    base = reduced_dipole_fine(atom, line)
    ph   = _phase(f2 + J1 + I + 1)
    pref = sqrt((2 * J1 + 1) * (2 * f2 + 1))
    sj   = wigner6j(J1, J2, 1, f2, f1, I)
    return base * ph * pref * Float64(sj)
end

# -----------------------------------------------------------------------------
# Polarizabilities (ports of scalar/vector/tensor_polarzability)
#
# Each sums over the lines OUT of the ground state's manifold and over the
# excited hyperfine levels of each line. The transition (angular) frequency
# reuses the precomputed hyperfine shifts:
#     om_trans = 2pi*(line.freq + e_hfs(excited F') - ground.energy).
# The Python `dipole_allowed`/q gate is commented out there, so these sums do
# NOT depend on beam polarization; that dependence lives in `light_shift`.
# `delta_f_cut` (Hz) skips terms within that many Hz of resonance (default 0).
# -----------------------------------------------------------------------------

function scalar_polarizability(atom::AtomData, ground::AtomicState, om_beam::Real;
                               delta_f_cut::Real = 0.0)
    F1 = f_value(ground)
    a  = 0.0
    for line in atom.lines
        line.from_manifold == ground.manifold_id || continue
        for (F2, e_exc) in _excited_flevels(atom, line.to_manifold)
            om_trans = line.freq + 2pi * (e_exc - ground.energy)
            denom   = om_trans^2 - om_beam^2
            abs(denom) <= 2 * abs(om_trans) * (2pi * delta_f_cut) && continue
            RDME = reduced_dipole_hyperfine(atom, line, F1, F2)
            a += (2 * om_trans * abs2(RDME)) / (3 * HBAR) / denom
        end
    end
    return a
end

function vector_polarizability(atom::AtomData, ground::AtomicState, om_beam::Real;
                               delta_f_cut::Real = 0.0)
    F1 = f_value(ground)
    a  = 0.0
    for line in atom.lines
        line.from_manifold == ground.manifold_id || continue
        for (F2, e_exc) in _excited_flevels(atom, line.to_manifold)
            om_trans = line.freq + 2pi * (e_exc - ground.energy)
            denom   = om_trans^2 - om_beam^2
            abs(denom) <= 2 * abs(om_trans) * (2pi * delta_f_cut) && continue
            RDME = reduced_dipole_hyperfine(atom, line, F1, F2)
            A = _phase(F1 + F2 + 1)
            B = F1 == 0 ? 0.0 :
                sqrt(6 * F1 * (2F1 + 1) / (F1 + 1)) * Float64(wigner6j(1, 1, 1, F1, F1, F2))
            C = om_trans * abs2(RDME)
            a += (A * B * C) / (HBAR * denom)
        end
    end
    return a
end

function tensor_polarizability(atom::AtomData, ground::AtomicState, om_beam::Real;
                               delta_f_cut::Real = 0.0)
    F1 = f_value(ground)
    a  = 0.0
    for line in atom.lines
        line.from_manifold == ground.manifold_id || continue
        for (F2, e_exc) in _excited_flevels(atom, line.to_manifold)
            om_trans = line.freq + 2pi * (e_exc - ground.energy)
            denom   = om_trans^2 - om_beam^2
            abs(denom) <= 2 * abs(om_trans) * (2pi * delta_f_cut) && continue
            RDME = reduced_dipole_hyperfine(atom, line, F1, F2)
            A = _phase(F1 + F2)
            B = (F1 == 0 || (2F1 - 1) == 0) ? 0.0 :
                sqrt(40 * F1 * (2F1 - 1) * (2F1 + 1) / (3 * (F1 + 1) * (2F1 + 3))) *
                    Float64(wigner6j(1, 1, 2, F1, F1, F2))
            C = om_trans * abs2(RDME)
            a += (A * B * C) / (HBAR * denom)
        end
    end
    return a
end

# -----------------------------------------------------------------------------
# Light shift (port of get_total_light_shift, parametric gamma/theta form)
# -----------------------------------------------------------------------------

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

    as = scalar_override === nothing ?
        scalar_polarizability(atom, state, om_beam; delta_f_cut) : float(scalar_override)
    av = vector_polarizability(atom, state, om_beam; delta_f_cut)
    at = tensor_polarizability(atom, state, om_beam; delta_f_cut)

    Bv = sin(2 * beam.gamma)
    Cv = F1 == 0 ? 0.0 : mF1 / (2 * F1)
    Bt = (F1 == 0 || (2F1 - 1) == 0) ? 0.0 :
         (3 * mF1^2 - F1 * (F1 + 1)) / (F1 * (2F1 - 1))
    Ct = (3 * cos(beam.theta)^2 - 1) / 2

    pref = -beam.intensity / (2 * C0 * EPS0) * UNIT_CONVERT
    return pref * (as + av * Bv * Cv + at * Bt * Ct)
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
Om^2/(4Del), and 0 when Del ~ 0. Om and Del are angular (rad/s); the Python hbar prefactor
is dropped so the result is already a frequency.
"""
simple_light_shift(Om::Real, Del::Real) = isapprox(Del, 0.0) ? 0.0 : Om^2 / (4 * Del)

end # module Polarizability