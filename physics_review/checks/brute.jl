include(joinpath(@__DIR__,"..","..","OOT.jl"))
using .OOT, LinearAlgebra, WignerSymbols
const PE = OOT.PolarizabilityExplorer; const OP = OOT.OOTPhysics
const C0=299792458.0; const EPS0=8.8541878128e-12; const HBAR=6.62607015e-34/2π
# spherical unit vectors e_q (q=-1,0,1) ; field spherical comps E_q = e_q^* . E
eq(q) = q==1 ? -[1,im,0]/sqrt(2) : q==-1 ? [1,-im,0]/sqrt(2) : ComplexF64[0,0,1]
# Build dipole Cartesian matrix blocks <n|d_k|a> for manifold F (descending m), intermediate Fn
function dipole_block(F, Fn, r, upper::Bool)
    ma = F:-1:-F; mn = Fn:-1:-Fn
    D = [zeros(ComplexF64,length(mn),length(ma)) for _ in 1:3]  # Cartesian x,y,z of <n|d|a>
    for (i,m2) in enumerate(mn), (j,m1) in enumerate(ma), q in -1:1
        if upper  # <n m2|d_q|a m1> = (-1)^{Fn-m2} 3j(Fn 1 F; -m2 q m1) r
            v = (-1)^Int(Fn-m2)*Float64(wigner3j(Fn,1,F,-m2,q,m1))*r
            # d = sum_q d_q e_q^*  (since d_q = e_q . d) -> Cartesian comp k: sum_q d_q conj(e_q)[k]
            for k in 1:3; D[k][i,j] += v*conj(eq(q)[k]); end
        else      # <a m1|d_q|n m2> = (-1)^{F-m1} 3j(F 1 Fn; -m1 q m2) r ; then <n|d_k|a> = conj(<a|d_k|n>)
            v = (-1)^Int(F-m1)*Float64(wigner3j(F,1,Fn,-m1,q,m2))*r
            for k in 1:3; D[k][i,j] += conj(v*conj(eq(q)[k])); end
        end
    end
    D
end
function brute_H(model, F, Efield, λ)  # Efield: complex amplitude ℰ (V/m), E(t)=Re(ℰ e^{-iωt}); returns H/ħ (rad/s)
    ω = 2π*C0/λ; n = Int(2F+1); H = zeros(ComplexF64,n,n)
    for t in model.terms
        upper = t.omega > 0
        D = dipole_block(F, t.Fp, sqrt(t.d2), upper)
        dE  = sum(D[k]*Efield[k] for k in 1:3)        # <n|d.ℰ|a>
        dEc = sum(D[k]*conj(Efield[k]) for k in 1:3)  # <n|d.ℰ*|a>
        ωn = t.omega
        # H_ab = -(1/4) Σ [ <a|d.ℰ*|n><n|d.ℰ|b>/(ħ(ωn-ω)) + <a|d.ℰ|n><n|d.ℰ*|b>/(ħ(ωn+ω)) ]
        # <a|d.ℰ*|n> = conj(<n|d.ℰ|a>)
        H .+= -(1/4)*(dE'*dE/(HBAR*(ωn-ω)) + dEc'*dEc/(HBAR*(ωn+ω)))
    end
    H/HBAR
end
# --- test 1: arbitrary complex polarization, compare with code's Le Kien form
model = OOT.COOLING_VECTOR_TENSOR_MODEL; λ = 1479.734e-9
a = PE.polarizabilities(model, λ*1e9)
using Random; Random.seed!(3)
A = randn(ComplexF64,3); I0 = 1e5; A .*= sqrt(I0)/norm(A)     # intensity units |A|^2 = I
ℰ = A*sqrt(2/(C0*EPS0))
Hb = brute_H(model, 3//2, ℰ, λ)
S = OOT.COOLING_SPIN
spin = real.((im/2).*OP.cross3(conj.(A),A))
Q = [real(conj(A[i])*A[j]) - (i==j ? sum(abs2,A)/3 : 0) for i in 1:3, j in 1:3]
scale = -1/(2C0*EPS0*HBAR)
Hc = scale*a.scalar*sum(abs2,A)*Matrix{ComplexF64}(I,4,4) .+ sum(OP.vector_stark_scale(1.5)/HBAR*a.vector*spin[j]*S[j] for j in 1:3) .+
     scale*a.tensor*sum(Q[i,j]*OOT.SPIN_QUADRUPOLES[i,j] for i in 1:3, j in 1:3)
println("max |Hbrute - Hcode| / max|Hbrute| = ", maximum(abs, Hb-Hc)/maximum(abs,Hb))
println("eig brute (kHz): ", round.(eigvals(Hermitian(Hb))/2π/1e3,digits=3))
println("eig code  (kHz): ", round.(eigvals(Hermitian(Hc))/2π/1e3,digits=3))
# ground state too
gm = OOT.GROUND_POLARIZABILITY_MODEL; ag = PE.polarizabilities(gm, λ*1e9)
Hbg = brute_H(gm, 1//2, ℰ, λ)
Hcg = scale*ag.scalar*sum(abs2,A)*Matrix{ComplexF64}(I,2,2) .+ sum(OP.vector_stark_scale(0.5)/HBAR*ag.vector*spin[j]*OOT.GROUND_SPIN[j] for j in 1:3)
println("ground: rel diff = ", maximum(abs,Hbg-Hcg)/maximum(abs,Hbg), "   vector part brute (Hz): ", (eigvals(Hermitian(Hbg))[2]-eigvals(Hermitian(Hbg))[1])/2π)
