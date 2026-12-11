# Dressed detuning, vector-gradient signs and linear stability at archived combined settings.
include(joinpath(@__DIR__,"..","..","OOT.jl"))
using .OOT, LinearAlgebra, Printf
const S = OOT.COOLING_SPIN
function grad_signs(cfg)
    dH = OOT.stark_derivatives((0.,0.,0.),cfg.trap)
    G = [real(tr(dH[i][2]*S[j]))/real(tr(S[j]*S[j])) for j in 1:3, i in 1:3]  # grating-frame spin comp j, d/dx_i
    Gc = OOT.OOTPhysics.TRANSVERSE_Q' * G
    diag(Gc)
end
settings = [("default",51.5,-3248.2,412.,100e-6), ("verify(206)",51.5,-3248.2,206.,100e-6),
    ("d206",.5,-450.,206.,120e-6),("d309",2.,-710.,309.,120e-6),("d412",2.,-930.,412.,120e-6),
    ("g1",2.5,-540.,206.,120e-6),("g2",3.5,-790.,309.,120e-6),("g3",1.,-450.,206.,120e-6),
    ("g4",1.5,-480.,206.,120e-6),("g5",8.,-770.,206.,120e-6),
    ("displaced only",0.,-400.,206.,120e-6),("previous_combined",38.625,-2368.3285,103.,100e-6)]
for (name,a,b,d,w) in settings
    cfg = OOT.initialize_oot(;geometry=:combined,atom_count=1,auxiliary_power=a*1e-3,auxiliary_waist=w,
        displaced_power=d*1e-3,detuning=1e3b)
    H = OOT.local_stark_hamiltonians((0.,0.,0.),cfg.trap)
    sc = real(tr(H[2]))/4/2π/1e3 - real(tr(H[1]))/2/2π/1e3
    c = OOT.local_force_coefficients(cfg)
    g = grad_signs(cfg)
    gnew = OOT.vector_gradient_diagonal(cfg.trap)
    @assert all(isapprox.(g,gnew;rtol=1e-12))
    # Fictitious-field gradient dB_i/dx_i = ħ g_i/(g_F' μ_B), converted from T/m to G/cm.
    bfict = g .* OOT.OOTPhysics.HBAR ./ (cfg.trap.excited.gF*OOT.OOTPhysics.MU_B) .* 100
    hel = [l.polarization===OOT.RIGHT_CIRCULAR ? "+" : "-" for l in cfg.molasses_lasers[1:2:end]]
    @printf("%-18s δ_eff %7.1f kHz | dB_fict/dx diag (G/cm) %8.2f %8.2f %8.2f | forward helicities %s | Jdiag %s | maxReλ %8.3g\n",
        name, 1e3b/1e3 - sc, bfict..., join(hel), string(round.(diag(c.position_jacobian),sigdigits=2)), maximum(real,c.eigenvalues))
end
