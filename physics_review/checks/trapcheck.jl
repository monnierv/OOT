include(joinpath(@__DIR__,"..","..","OOT.jl"))
using .OOT, LinearAlgebra, Printf
const OP=OOT.OOTPhysics
for geom in (:transverse,:combined)
    cfg = OOT.initialize_oot(; geometry=geom, atom_count=1)
    c = OOT.local_force_coefficients(cfg)
    println("== $geom ==")
    println(" force at origin (N): ", c.force)
    println(" position Jacobian (N/m):"); display(round.(c.position_jacobian,sigdigits=3))
    println(" eig(J) = ", round.(eigvals(Symmetric((c.position_jacobian+c.position_jacobian')/2)),sigdigits=3), "  antisym part norm = ", norm(c.position_jacobian-c.position_jacobian')/2)
    println(" damping diag (kg/s): ", c.beta)
    println(" max Re(eig) mech: ", maximum(real,c.eigenvalues))
    # Stark spectrum at origin and scalar shift
    H = OOT.local_stark_hamiltonians((0.,0.,0.),cfg.trap)
    eg = eigvals(Hermitian(H[1]))/2π; ee = eigvals(Hermitian(H[2]))/2π
    @printf(" ground shifts (kHz) %s ; excited (kHz) %s\n", string(round.(eg/1e3,digits=2)), string(round.(ee/1e3,digits=2)))
    println(" bare detuning (kHz) = ", (cfg.molasses_lasers[1].frequency-OOT.resonance)/1e3, "  helicities: ", [l.polarization for l in cfg.molasses_lasers])
    # excited vector-gradient matrix along cooling axes via finite difference of H_e projected
    dH = OOT.stark_derivatives((0.,0.,0.),cfg.trap)
    # project derivative of He onto vector part: Tr(dHe * F_j)/Tr(F_j^2)
    S = OOT.COOLING_SPIN
    G = [real(tr(dH[i][2]*S[j]))/real(tr(S[j]*S[j])) for j in 1:3, i in 1:3]  # d(vector coeff along grating axis j)/d x_i (cooling frame)
    Gc = OP.TRANSVERSE_Q' * G   # rotate spin component back to cooling frame
    println(" vector-shift gradient (rad/s/m per unit F, rows=field comp in cooling frame, cols=d/dx_i):"); display(round.(Gc/2π/1e6, sigdigits=3)); println(" (MHz/m)  trace = ", tr(Gc)/2π/1e6)
end
