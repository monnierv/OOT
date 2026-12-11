include(joinpath(@__DIR__,"..","..","OOT.jl"))
using .OOT, LinearAlgebra, Printf
function report(label; kw...)
    cfg = OOT.initialize_oot(; atom_count=1, kw...)
    c = OOT.local_force_coefficients(cfg)
    H = OOT.local_stark_hamiltonians((0.,0.,0.),cfg.trap)
    ee = eigvals(Hermitian(H[2]))/2π/1e3; eg = eigvals(Hermitian(H[1]))/2π/1e3
    sc = real(tr(H[2]))/4/2π/1e3 - real(tr(H[1]))/2/2π/1e3
    δ = (cfg.molasses_lasers[1].frequency-OOT.resonance)/1e3
    @printf("%s\n  levels (kHz) %s, mean shift %.1f kHz, bare δ %.1f kHz -> δ_eff %.1f kHz\n", label, string(round.(ee .- eg[1],digits=1)), sc, δ, δ-sc)
    @printf("  diag J (N/m) %s   damping %s   max Re eig %.3g\n", string(round.(diag(c.position_jacobian),sigdigits=3)), string(round.(c.beta,sigdigits=3)), maximum(real,c.eigenvalues))
end
report("combined default"; geometry=:combined)
report("combined, 206 mW displaced"; geometry=:combined, displaced_power=0.206)
report("combined study point"; geometry=:combined, auxiliary_power=2e-3, auxiliary_waist=120e-6, detuning=-930e3)
report("transverse default"; geometry=:transverse)
