module OpticalPhysics

using LinearAlgebra

export C0, EPS0, HBAR, HPLANCK, KB, MU_B, MU_N, AU_POLARIZABILITY
export optical_spin, stark_energy, fictitious_field, gaussian_intensity_gradient
export GaussianBeam, gaussian_peak, grating_wavevector, coherent_observables
export saturation_intensity, scattering_rate, tesla_to_gauss, gradient_to_gauss_per_cm

const C0 = 299792458.0
const EPS0 = 8.8541878128e-12
const HPLANCK = 6.62607015e-34
const HBAR = HPLANCK / (2π)
const KB = 1.380649e-23
const MU_B = 9.2740100783e-24
const MU_N = 5.0507837461e-27
const AU_POLARIZABILITY = 1.64877727436e-41
const ILLUSTRATIVE_VECTOR_POLARIZABILITY = 1e5 * AU_POLARIZABILITY

optical_spin(epsilon) = real.(im .* cross(conj.(epsilon), epsilon))

"""Diagonal Stark energy in J. Polarizabilities are SI and spin is i(ε* × ε)."""
function stark_energy(as, av, at, intensity, F, mF, spin_projection, pi_fraction)
    vector = F == 0 ? 0.0 : av * (mF / (2F)) * spin_projection
    tensor = F < 1 ? 0.0 :
        at * (3mF^2 - F * (F + 1)) / (F * (2F - 1)) * (3pi_fraction - 1) / 2
    return -intensity * (as + vector + tensor) / (2C0 * EPS0)
end

"""Equivalent Zeeman field in tesla. Returns nothing when the Zeeman map is undefined."""
function fictitious_field(av, intensity, F, gF, spin)
    (F == 0 || gF == 0) && return nothing
    return (-av * intensity / (4C0 * EPS0 * MU_B * gF * F)) .* spin
end

gaussian_peak(power, waist) = 2power / (π * waist^2)
rayleigh_range(waist, wavelength) = π * waist^2 / wavelength

# Intensity relative to the on-axis waist intensity and partial derivatives
# with respect to longitudinal distance z and squared transverse distance r².
function gaussian_envelope(z, r2, waist, rayleigh)
    expansion = 1 + (z / rayleigh)^2
    w2 = waist^2 * expansion
    radial_term = 2r2 / w2
    envelope = exp(-radial_term) / expansion
    axial_derivative = envelope * (radial_term - 1) * 2z / (rayleigh^2 * expansion)
    radial_derivative = -2envelope / w2
    return envelope, axial_derivative, radial_derivative
end

grating_wavevector(wavelength, half_angle) = 4π * sin(half_angle) / wavelength
saturation_intensity(wavelength, decay_rate) = π * HPLANCK * C0 * decay_rate / (3wavelength^3)
scattering_rate(delta, decay_rate, saturation) =
    (decay_rate / 2) * saturation / (1 + saturation + (2delta / decay_rate)^2)
tesla_to_gauss(field) = 1e4 .* field
gradient_to_gauss_per_cm(gradient) = 100 .* gradient

struct GaussianBeam
    power::Float64
    waist::Float64
    wavelength::Float64
    center::Vector{Float64}
    direction::Vector{Float64}
    polarization::Vector{ComplexF64}

    function GaussianBeam(power, waist, wavelength, center, direction, polarization)
        isfinite(power) && power >= 0 && isfinite(waist) && waist > 0 &&
            isfinite(wavelength) && wavelength > 0 || throw(ArgumentError("invalid beam parameters"))
        all(v -> length(v) == 3 && all(isfinite, v), (center, direction, polarization)) ||
            throw(ArgumentError("center, direction and polarization must be finite 3-vectors"))
        k = collect(Float64, direction)
        e = collect(ComplexF64, polarization)
        norm(k) > 0 && norm(e) > 0 || throw(ArgumentError("zero direction or polarization"))
        k = normalize(k)
        e = normalize(e)
        abs(dot(k, e)) <= 1e-10 || throw(ArgumentError("polarization must be transverse"))
        return new(power, waist, wavelength, collect(Float64, center), k, e)
    end
end

"""Return local time-averaged intensity (W/m²) and its gradient (W/m³)."""
function gaussian_intensity_gradient(beam::GaussianBeam, position)
    offset = collect(position) - beam.center
    z = dot(offset, beam.direction)
    transverse = offset - z * beam.direction
    r2 = sum(abs2, transverse)
    rayleigh = rayleigh_range(beam.waist, beam.wavelength)
    envelope, axial, radial = gaussian_envelope(z, r2, beam.waist, rayleigh)
    peak = gaussian_peak(beam.power, beam.waist)
    gradient = peak .* (axial .* beam.direction .+ 2radial .* transverse)
    return peak * envelope, gradient
end

"""Combine phase-coherent fields given in sqrt(W/m²) units at the same frequency."""
function coherent_observables(fields)
    amplitude = sum(fields)
    intensity = sum(abs2, amplitude)
    return (; intensity, spin_intensity=real.(im .* cross(conj.(amplitude), amplitude)))
end

end
