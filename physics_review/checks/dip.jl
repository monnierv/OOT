include(joinpath(@__DIR__,"..","..","OOT.jl"))
using .OOT, LinearAlgebra
D = OOT.LAB_DIPOLES  # q=-1,0,1 ; maps ground(2, desc) -> excited(4, desc)
Fe = OOT.COOLING_SPIN; Fg = OOT.GROUND_SPIN
Fp(F) = F[1] + im*F[2]; 
# Rank-1 tensor operator: [J_z, T_q] = q T_q ; [J_+, T_q] = sqrt(2 - q(q+1)) T_{q+1}, with J acting as Fe*T - T*Fg
for (i,q) in enumerate(-1:1)
    cz = Fe[3]*D[i] - D[i]*Fg[3]
    println("q=$q  [Jz,T]-qT = ", maximum(abs, cz - q*D[i]))
    if q < 1
        cp = Fp(Fe)*D[i] - D[i]*Fp(Fg)
        println("     [J+,T]-c T_{q+1} = ", maximum(abs, cp - sqrt(2-q*(q+1))*D[i+1]))
    end
end
println("sum_q D_q D_q^† (should be I on excited) = ", round.(real(sum(d*d' for d in D)),digits=12))
# Two-level check: single sigma+ beam along z, atom pumped; compare steady-state scattering to Γ/2 s/(1+s+4δ²/Γ²)
cfg = OOT.initialize_oot(; atom_count=1, lasers=(OOT.LaserParams(OOT.resonance-100e3, 2.0*OOT.cooling_saturation_intensity, 1, OOT.RIGHT_CIRCULAR; axis=3, jones=(1/sqrt(2),im/sqrt(2),0.)),
                                                OOT.LaserParams(OOT.resonance-100e3, 0.0, -1, OOT.RIGHT_CIRCULAR; axis=3)),
                         optical_trap=false, optical_pumping=true, pumping_basis=:local, stimulated_emission=true)
st = OOT.dressed_stationary(cfg,(0.,0.,0.),(0.,0.,0.))
Γ = OOT.OpticalPumping.GAMMA; s=2.0; δ=2π*(-100e3)
println("spontaneous rate sim = ", st.spontaneous, "   two-level theory = ", Γ/2*s/(1+s+4δ^2/Γ^2))
println("force sim = ", st.force[3], "  theory ħk*R = ", 6.62607015e-34/OOT.molasses_wavelength*Γ/2*s/(1+s+4δ^2/Γ^2))
