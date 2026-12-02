module OpticalPhysics

export C0, HPLANCK, KB, saturation_intensity

const C0 = 299792458.0
const HPLANCK = 6.62607015e-34
const KB = 1.380649e-23

saturation_intensity(wavelength, decay_rate) =
    π * HPLANCK * C0 * decay_rate / (3 * wavelength^3)

end
