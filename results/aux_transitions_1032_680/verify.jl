# Verification of the extended-atom polarizabilities:
#  (1) PolarizabilityExplorer (OOT Hamiltonian convention) vs an independent hyperfine-resolved sum;
#  (2) the full second-order Stark Hamiltonian, built from dipole matrices for a random complex
#      polarization, vs the code's scalar + vector + tensor Hamiltonian (OOTPhysics operators);
#  (3) the extended atom reproduces the default model at 1479.734 nm.
include(joinpath(@__DIR__,"model.jl"))
const OP = OOT.OOTPhysics
eq(q) = q==1 ? -[1,im,0]/sqrt(2) : q==-1 ? [1,-im,0]/sqrt(2) : ComplexF64[0,0,1]
function dipole_block(F,Fn,r,upper)
    ma = F:-1:-F; mn = Fn:-1:-Fn
    D = [zeros(ComplexF64,length(mn),length(ma)) for _ in 1:3]
    for (i,m2) in enumerate(mn), (j,m1) in enumerate(ma), q in -1:1
        if upper
            v = (-1)^Int(Fn-m2)*Float64(wigner3j(Fn,1,F,-m2,q,m1))*r
            for k in 1:3; D[k][i,j] += v*conj(eq(q)[k]); end
        else
            v = (-1)^Int(F-m1)*Float64(wigner3j(F,1,Fn,-m1,q,m2))*r
            for k in 1:3; D[k][i,j] += conj(v*conj(eq(q)[k])); end
        end
    end
    D
end
function brute_H(model,F,E,nm)
    ω = 2π*C0*1e9/nm; n = Int(2F+1); H = zeros(ComplexF64,n,n)
    for t in model.terms
        D = dipole_block(F,t.Fp,sqrt(t.d2),t.omega>0)
        dE = sum(D[k]*E[k] for k in 1:3); dEc = sum(D[k]*conj(E[k]) for k in 1:3)
        H .+= -(1/4)*(dE'*dE/(HBAR*(t.omega-ω)) + dEc'*dEc/(HBAR*(t.omega+ω)))
    end
    H/HBAR
end
atom,_ = extended_atom()
p = nominal(); r = Response(atom,p)
e = PE.polarizability_model(3,3;atom); g = PE.polarizability_model(1,1;atom)
Random.seed!(7)
worst = 0.0
println("  λ (nm)   |H_brute−H_code|/|H| (³P₁)   (¹S₀)    indep-vs-PE (s,v,t) rel")
for nm in (1479.734, 1000.0, 1031.5, 1032.2, 1032.7, 1034.0, 1036.1, 1100.0, 650.0, 679.9, 680.4, 710.0)
    A = randn(ComplexF64,3); A .*= sqrt(1e5)/norm(A); E = A*sqrt(2/(C0*EPS0))
    a = PE.polarizabilities(e,nm); ag = PE.polarizabilities(g,nm)
    spin = real.((im/2).*OP.cross3(conj.(A),A))
    Q = [real(conj(A[i])*A[j]) - (i==j ? sum(abs2,A)/3 : 0) for i in 1:3, j in 1:3]
    sc = -1/(2C0*EPS0*HBAR)
    Hc = sc*a.scalar*sum(abs2,A)*Matrix{ComplexF64}(I,4,4) .+ sum(OP.vector_stark_scale(1.5)/HBAR*a.vector*spin[j]*OOT.COOLING_SPIN[j] for j in 1:3) .+
         sc*a.tensor*sum(Q[i,j]*OOT.SPIN_QUADRUPOLES[i,j] for i in 1:3, j in 1:3)
    Hb = brute_H(e,3//2,E,nm)
    Hcg = sc*ag.scalar*sum(abs2,A)*Matrix{ComplexF64}(I,2,2) .+ sum(OP.vector_stark_scale(0.5)/HBAR*ag.vector*spin[j]*OOT.GROUND_SPIN[j] for j in 1:3)
    Hbg = brute_H(g,1//2,E,nm)
    x = maximum(abs,Hb-Hc)/maximum(abs,Hb); y = maximum(abs,Hbg-Hcg)/maximum(abs,Hbg)
    b = independent_pol(atom,nm); c = pol(r,nm)
    z = maximum(abs.(([b.s,b.v,b.t] .- [c.s-r.rem_s,c.v,c.t-r.rem_t]) ./ [b.s,b.v,b.t]))
    global worst = max(worst,x,y,z)
    @printf("%9.3f   %10.2e            %10.2e   %10.2e\n", nm, x, y, z)
end
d = PE.polarizabilities(OOT.COOLING_VECTOR_TENSOR_MODEL,REF_NM); c = pol(r,REF_NM)
@printf("1479.734 nm: extended s %.6g v %.6g t %.6g | default s %.6g v %.6g t %.6g (a.u.)\n",
        c.s,c.v,c.t,d.scalar/AU,d.vector/AU,d.tensor/AU)
@printf("worst relative discrepancy: %.2e\n", worst)
worst < 1e-8 || error("verification failed")
