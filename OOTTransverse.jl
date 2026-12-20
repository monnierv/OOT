# Shared physical parameters and Hamiltonians for the transverse geometry.
# Provisional default: 6.6 GHz blue of the (6s5d)³D₁ F′=1/2 line, with the power that
# reproduces the 1479.734 nm / 51.5 mW central vector-Stark gradient (|αv|/λ scaling).
const TRANSVERSE_WAVELENGTH = 1539.1e-9
const TRANSVERSE_POWER = 18.7e-3
# The combined geometry keeps its 1479.734 nm calibration (its detuning was tuned there).
const COMBINED_WAVELENGTH = 1479.734e-9
const COMBINED_REFERENCE_POWER = 51.5e-3
const TRANSVERSE_WAIST = 200e-6
const TRANSVERSE_HALF_ANGLE = 0.01
# Bare cooling detuning. At 1539.1 nm / 18.7 mW the central differential scalar shift is
# about −650 kHz; +325 kHz was best in a 20-atom, 50 ms scan over +250…+550 kHz; set to +333 kHz.
# (Previous 1479.734 nm / 51.5 mW default: −882 kHz, ≈ −200 kHz at the dressed centre.)
const TRANSVERSE_DETUNING = 333e3
const GROUND_POLARIZABILITY_MODEL = PolarizabilityExplorer.polarizability_model(1,1)

function transverse_setup(wavelength,half_angle,power; waist=TRANSVERSE_WAIST)
    isfinite(power) && power>0 || throw(ArgumentError("auxiliary_power must be positive and finite"))
    nominal = OOTPhysics.transverse_pairs(;wavelength,half_angle)
    power_scale = power/sum(p->sum(p.beam.powers),nominal)
    pairs = OOTPhysics.transverse_pairs(;wavelength,half_angle,power_scale,
                                        waists=(waist,waist))
    responses = map(pairs) do pair
        map(model->PolarizabilityExplorer.polarizabilities(model,pair.beam.wavelength*1e9),
            (GROUND_POLARIZABILITY_MODEL,COOLING_VECTOR_TENSOR_MODEL))
    end
    all(a->all(b->all(isfinite,values(b)),a),responses) ||
        throw(ArgumentError("auxiliary wavelength lies inside the polarizability model's resonance exclusion"))
    return pairs,responses
end

function transverse_lasers(pairs,responses,detuning,intensity,waist)
    directions = map(a->a./norm(a),OOTPhysics.COOLING_AXES_3D)
    gradient = zeros(3,3)
    for (pair,alpha) in zip(pairs,responses)
        gradients = OOTPhysics.pair_spin(pair,0.,0.,0.).gradients
        for i in 1:3
            gradient[:,i] .+= alpha[2].vector .* gradients[i]
        end
    end
    return ntuple(6) do i
        axis = (i+1)÷2
        u = directions[axis]
        sign = isodd(i) ? 1 : -1
        helicity = dot(u,gradient*collect(u))<0 ? -sign : sign
        LaserParams(resonance+detuning,intensity,sign,helicity==1 ? RIGHT_CIRCULAR : LEFT_CIRCULAR;
                    axis,waist,propagation_axis=u)
    end
end

function transverse_hamiltonians(pairs,responses,position,tensor_enabled; optical_moments=nothing)
    H = (zeros(ComplexF64,2,2),zeros(ComplexF64,4,4))
    scalar = (0.,0.)
    vector = ((0.,0.,0.),(0.,0.,0.))
    Q = zeros(3,3)
    for (index,(pair,alpha)) in enumerate(zip(pairs,responses))
        sample = isnothing(optical_moments) ? OOTPhysics.pair_spin(pair,position...) : optical_moments(index)
        scalar = ntuple(i->scalar[i]+alpha[i].scalar*sample.intensity,2)
        vector = ntuple(i->vector[i].+alpha[i].vector.*sample.spin,2)
        tensor_enabled && (Q .+= alpha[2].tensor .* (isnothing(optical_moments) ?
            OOTPhysics.polarization_quadrupole((pair,),position) : sample.Q))
    end
    scale = -1/(2C0*OOTPhysics.EPS0*OOTPhysics.HBAR)
    # The local spinors retain the original grating-frame magnetic basis.
    # Express spatial spin and polarization tensors in that basis.
    if OOTPhysics.rotated_gratings(pairs)
        vector = map(OOTPhysics.to_grating_frame,vector)
        R = OOTPhysics.TRANSVERSE_Q
        Q = R*Q*R'
    end
    for (i,F,operators) in ((1,0.5,GROUND_SPIN),(2,1.5,COOLING_SPIN))
        vector_scale = OOTPhysics.vector_stark_scale(F)/OOTPhysics.HBAR
        for j in axes(H[i],1)
            H[i][j,j] = scale*scalar[i]
        end
        for j in 1:3
            H[i] .+= (vector_scale*vector[i][j]) .* operators[j]
        end
    end
    if tensor_enabled
        for j in 1:3, i in 1:3
            H[2] .+= (scale*Q[i,j]) .* SPIN_QUADRUPOLES[i,j]
        end
    end
    return H
end
