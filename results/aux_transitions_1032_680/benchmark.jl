# ¹⁷⁴Yb benchmark: ¹S₀–³P₁ magic wavelengths near 1036 nm [Zheng et al., PRA 102, 062805 (2020)].
# J = 1 manifold (I = 0, no hyperfine), linear polarization parallel to B (θp = 0):
#   Δm = 0  (³P₁ m = 0):   α = α₀ − 2α₂   → measured 1035.68(4) nm
#   |Δm| = 1 (³P₁ m = ±1): α = α₀ + α₂    → measured 1036.12(3) nm
# The vector term vanishes for linear polarization. Outputs: benchmark.csv, benchmark_fit.txt.
include(joinpath(@__DIR__,"model.jl"))
using Statistics
const EXP = (π=(1035.68,0.04), σ=(1036.12,0.03))

function bisect(f,a,b)
    fa = f(a); signbit(fa)==signbit(f(b)) && return NaN
    for _ in 1:40; m=(a+b)/2; fm=f(m); signbit(fm)==signbit(fa) ? (a=m; fa=fm) : (b=m); end
    (a+b)/2
end
"""Magic wavelengths (nm) for parameters p: first zero of α(³P₁) − α(¹S₀) red of the ¹D₂ line."""
function magic(p)
    atom,_ = extended_atom(p; two_i=0, hyperfine=false)
    r = Response(atom,p; two_f=2)
    fπ(nm) = (a=pol(r,nm); a.s-2a.t-a.g); fσ(nm) = (a=pol(r,nm); a.s+a.t-a.g)
    xs = 1032.6:0.05:1048.0
    root(f) = (k = findfirst(i -> signbit(f(xs[i]))!=signbit(f(xs[i+1])), 1:length(xs)-1);
               isnothing(k) ? NaN : bisect(f,xs[k],xs[k+1]))
    (π=root(fπ), σ=root(fσ))
end
"""Least-squares fit of (⟨³P₁‖d‖¹D₂⟩, α₀(³P₁) static) to both magic wavelengths, others fixed in p."""
function fit(p; x0=(0.40,p.static_P1))
    x = collect(x0)
    res(x) = (m = magic(merge(p,(me_P1_D2s=x[1],static_P1=x[2]))); [(m.π-EXP.π[1])/EXP.π[2],(m.σ-EXP.σ[1])/EXP.σ[2]])
    for _ in 1:12
        f = res(x); h = [1e-3,0.5]
        J = hcat([(res(x .+ h[i].*(1:2 .== i)) .- f)./h[i] for i in 1:2]...)
        any(!isfinite, J) && return (x=[NaN,NaN], chi2=NaN, J=J)
        dx = -(J\f); x .+= dx
        norm(dx ./ [1e-4,1e-2]) < 1 && break
    end
    f = res(x); J = hcat([(res(x .+ [1e-3,0.5][i].*(1:2 .== i)) .- f)./[1e-3,0.5][i] for i in 1:2]...)
    (x=x, chi2=sum(abs2,f), J=J)
end

if abspath(PROGRAM_FILE) == @__FILE__
    p = nominal(PARAMETERS)   # literature values (Porsev 0.54) before the fit
    m0 = magic(p)
    @printf("Porsev/Bowers nominal (⟨³P₁‖d‖¹D₂⟩ = %.2f): π %.3f nm, σ %.3f nm (exp %.2f(4), %.2f(3))\n",
            p.me_P1_D2s, m0.π, m0.σ, EXP.π[1], EXP.σ[1])
    # Prior Monte Carlo (no fit): spread of the predicted magic wavelengths
    rng = MersenneTwister(2026)
    prior = [magic(sample_parameters(rng, PARAMETERS)) for _ in 1:200]
    ok = filter(m -> isfinite(m.π) && isfinite(m.σ), prior)
    @printf("prior MC (%d/200 with both roots in 1032.6–1048 nm): π %.2f ± %.2f, σ %.2f ± %.2f nm\n",
            length(ok), mean(m.π for m in ok), std(m.π for m in ok), mean(m.σ for m in ok), std(m.σ for m in ok))
    # Fit at nominal other parameters, with covariance from the Jacobian
    f0 = fit(p); C = inv(f0.J'*f0.J)
    @printf("fit: ⟨³P₁‖d‖¹D₂⟩ = %.4f ± %.4f, α₀(³P₁) = %.1f ± %.1f a.u., χ² = %.2g, corr %.2f\n",
            f0.x[1], sqrt(C[1,1]), f0.x[2], sqrt(C[2,2]), f0.chi2, C[1,2]/sqrt(C[1,1]*C[2,2]))
    # Fit repeated for parameter samples (other parameters + measured magic wavelengths resampled)
    fits = NamedTuple[]
    for k in 1:200
        q = sample_parameters(rng, PARAMETERS)

        s = fit(q; x0=(f0.x[1],f0.x[2]))
        isfinite(s.x[1]) && push!(fits,(me=s.x[1],a0=s.x[2],Cme=inv(s.J'*s.J)[1,1]))
    end
    me_sys = std(f.me for f in fits); me_stat = sqrt(mean(f.Cme for f in fits))
    a0_sys = std(f.a0 for f in fits)
    @printf("fit over %d parameter samples: ⟨³P₁‖d‖¹D₂⟩ = %.3f ± %.3f (param) ± %.3f (magic λ) ; α₀ spread %.1f a.u.\n",
            length(fits), mean(f.me for f in fits), me_sys, me_stat, a0_sys)
    me_fit = f0.x[1]; me_err = sqrt(me_sys^2+me_stat^2)
    open(joinpath(@__DIR__,"benchmark_fit.txt"),"w") do io
        println(io,"me_P1_D2s = $me_fit")
        println(io,"me_P1_D2s_err = $me_err")
        println(io,"static_P1_fit = $(f0.x[2])")
        println(io,"static_P1_fit_err = $(sqrt(C[2,2]+a0_sys^2))")
        @printf(io,"nominal_prediction_pi = %.4f\nnominal_prediction_sigma = %.4f\n",m0.π,m0.σ)
        @printf(io,"prior_mc_pi = %.3f ± %.3f\nprior_mc_sigma = %.3f ± %.3f\n",
                mean(m.π for m in ok), std(m.π for m in ok), mean(m.σ for m in ok), std(m.σ for m in ok))
    end
    # Magic wavelengths vs matrix element (for the README figure/table)
    open(joinpath(@__DIR__,"benchmark.csv"),"w") do io
        println(io,"me_P1_D2s,magic_pi_nm,magic_sigma_nm")
        for me in 0.30:0.01:0.60
            m = magic(merge(p,(me_P1_D2s=me,static_P1=f0.x[2]))); @printf(io,"%.2f,%.5f,%.5f\n",me,m.π,m.σ)
        end
    end
end
