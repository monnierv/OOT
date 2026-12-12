# Extended ¹⁷¹Yb atom and helper physics for the 1032 nm (³P₁ → ¹D₂) and
# 680 nm (³P₁ → ³S₁) auxiliary-transition study. The simulation's default
# `YB171` in Atom.jl is left untouched: this file builds its own atom from the
# Atom.jl data plus the levels and rates listed in `PARAMETERS`.
isdefined(Main,:OOT) || include(joinpath(@__DIR__, "..", "..", "OOT.jl"))
using .OOT, LinearAlgebra, Printf, Random
using WignerSymbols: wigner3j, wigner6j

const AT = OOT.Atom
const PE = OOT.PolarizabilityExplorer
const C0 = 299792458.0
const EPS0 = 8.8541878128e-12
const HPLANCK = 6.62607015e-34
const HBAR = HPLANCK/(2π)
const E_A0 = 8.4783536255e-30          # e·a₀ (C m)
const AU = PE.AU_POLARIZABILITY         # a.u. of polarizability (C² m² J⁻¹)
const CM = 29979245800.0                # Hz per cm⁻¹

# ----------------------------------------------------------------------------
# Atomic parameters. Value and 1σ uncertainty; references in README.md.
# Reduced E1 matrix elements are Racah-convention |⟨J‖d‖J′⟩| in e·a₀ [Porsev 1999, Table I].
# ----------------------------------------------------------------------------
const PARAMETERS = (
    me_P1_D2s  = (0.54, 0.10),   # ³P₁ – ¹D₂(5d6s)
    me_P2_D2s  = (0.38, 0.08),   # ³P₂ – ¹D₂
    me_1P1_D2s = (3.60, 0.70),   # ¹P₁ – ¹D₂ (only used if the lifetime is not imposed)
    tau_D2s    = (6.7e-6, 0.5e-6),   # ¹D₂ lifetime [Bowers et al. 1996]
    me_P0_S1   = (1.98, 0.10),   # ³P₀ – ³S₁(6s7s)
    me_P1_S1   = (3.53, 0.15),   # ³P₁ – ³S₁
    me_P2_S1   = (5.05, 0.20),   # ³P₂ – ³S₁
    me_1P1_S1  = (0.73, 0.15),   # ¹P₁ – ³S₁
    tau_S1     = (13.8e-9, 1.7e-9),  # ³S₁ lifetime [Kroeze et al. 2025, weighted mean]
    me_P1_S0s  = (0.22, 0.02),   # ³P₁ – ¹S₀(6s7s) [exp., Porsev Table I]
    me_1P1_S0s = (4.31, 0.80),   # ¹P₁ – ¹S₀(6s7s)
    tau_S0s    = (45.8e-9, 1.0e-9),  # ¹S₀(6s7s) lifetime
    A_D2s      = (-1.573e9, 0.008e9),  # ¹⁷¹Yb ¹D₂ hyperfine A (Hz) [JOSA B 9, 332 (1992)]
    # Frequency-independent remainders from states not in the sum (core, high Rydberg, 6s7p, 6p²…),
    # fixed by static targets: α(¹S₀) = 141(6) [Dzuba & Flambaum 2010], α₀(³P₁) = 278(15)
    # [Porsev 1999 Table III], α₂(³P₁) = 23.6(4) [weighted mean of three Stark measurements].
    static_S0  = (141.0, 6.0),
    static_P1  = (278.0, 15.0),
    static_P1T = (23.6, 0.4),
    leak_1P1   = 1e-7,           # ¹P₁ → ³D₁,₂ branching, order-of-magnitude bound (Honda et al. 1999)
)
# Adopted set: ⟨³P₁‖d‖¹D₂⟩ and α₀(³P₁) refitted to the ¹⁷⁴Yb magic wavelengths 1035.68(4) and
# 1036.12(3) nm [Zheng et al. 2020] by benchmark.jl; errors include the spread over all other
# parameters (see benchmark_fit.txt). Porsev's 0.54(10) predicts the magic wavelengths ≈2.3 nm too red.
const ADOPTED = merge(PARAMETERS, (me_P1_D2s=(0.424,0.028), static_P1=(268.0,23.0)))
nominal(p=ADOPTED) = map(x -> x isa Tuple ? first(x) : x, p)
"""Gaussian sample of every (value, σ) parameter; positive quantities are kept ≥ 5 % of nominal."""
function sample_parameters(rng, p=ADOPTED)
    draw(k,x) = x isa Tuple ? (k === :A_D2s ? x[1]+x[2]*randn(rng) : max(x[1]+x[2]*randn(rng), 0.05x[1])) : x
    NamedTuple{keys(p)}(map(draw, keys(p), values(p)))
end

# Term energies (cm⁻¹, NIST ASD) of the added levels, referenced to the ³P₁ centroid in Atom.jl.
const E_P1_CM = 17992.007
const E_D2S_CM = 27677.665      # 5d6s ¹D₂
const E_S0S_CM = 34350.65       # 6s7s ¹S₀
ids = (S0=1, P0=2, P1=3, P2=4, P1s=5, D1=6, D2=7, D3=8, S1=9, D1d=10, D2d=11, D2s=12, S0s=13)

einstein_A(me, omega, two_j_upper) = omega^3*(me*E_A0)^2/(3π*EPS0*HBAR*C0^3*(two_j_upper+1))
reduced_me(A, omega, two_j_upper) = sqrt(3π*EPS0*HBAR*C0^3*(two_j_upper+1)*A/omega^3)/E_A0

"""Extended ¹⁷¹Yb (or I=0 for `two_i=0`) atom. Returns (atom, info)."""
function extended_atom(p=nominal(); two_i=1, hyperfine=true)
    centers = collect(AT._YB171_CENTERS_HZ)
    push!(centers, AT._YB171_P1 + (E_D2S_CM-E_P1_CM)*CM)
    push!(centers, AT._YB171_P1 + (E_S0S_CM-E_P1_CM)*CM)
    manifolds = copy(AT._YB171_MANIFOLDS)
    push!(manifolds, AT.AtomicManifold(Int32(12),"(5d6s)1D2",0,2,4,1.0,p.A_D2s,0.0))
    push!(manifolds, AT.AtomicManifold(Int32(13),"(6s7s)1S0",0,0,0,0.0,0.0,0.0))
    if !hyperfine
        manifolds = [AT.AtomicManifold(m.id,m.label,m.two_s,m.l,m.two_j,m.gJ,0.0,0.0) for m in manifolds]
    end
    ω(l,u) = 2π*(centers[u]-centers[l])
    replaced = Set([(2,9),(3,9),(4,9)])
    channels = [(l,u,A) for (l,u,A) in AT._YB171_CHANNELS if (l,u) ∉ replaced]
    # ³S₁: branching from the Porsev matrix elements with ω³, total from the measured lifetime.
    s1 = [(2,p.me_P0_S1),(3,p.me_P1_S1),(4,p.me_P2_S1),(5,p.me_1P1_S1)]
    raw = [einstein_A(me,ω(l,9),2) for (l,me) in s1]
    append!(channels,[(l,9,r/sum(raw)/p.tau_S1) for ((l,_),r) in zip(s1,raw)])
    # ¹D₂: ³P₁ and ³P₂ partial rates from matrix elements; ¹P₁ takes the rest of the measured width.
    a31 = einstein_A(p.me_P1_D2s,ω(3,12),4); a32 = einstein_A(p.me_P2_D2s,ω(4,12),4)
    a1p = 1/p.tau_D2s - a31 - a32
    a1p_theory = einstein_A(p.me_1P1_D2s,ω(5,12),4)
    a1p = a1p > 0 ? a1p : a1p_theory
    append!(channels,[(3,12,a31),(4,12,a32),(5,12,a1p)])
    # ¹S₀(6s7s): ³P₁ from its matrix element, ¹P₁ takes the rest of the lifetime.
    a3s = einstein_A(p.me_P1_S0s,ω(3,13),0)
    append!(channels,[(3,13,a3s),(5,13,max(1/p.tau_S0s-a3s,0.0))])
    filter!(c -> c[3] > 1e-3, channels)   # drop the clock / M2 metadata entries
    lines = map(enumerate(channels)) do (k,(l,u,A))
        total = sum(c[3] for c in channels if c[2]==u)
        AT.AtomicLine(Int32(k),Int32(l),Int32(u),ω(l,u),A,A/total)
    end
    atom = AT.build_atom(two_i==1 ? "Yb-171 extended" : "Yb-174 extended", two_i, manifolds, lines; mass_kg=2.838465e-25)
    info = (; centers, channels, a1p_implied_me = reduced_me(a1p,ω(5,12),4), a1p_theory,
            tau_D2s_theory = 1/(a31+a32+a1p_theory))
    return atom, info
end

# ----------------------------------------------------------------------------
# Polarizabilities (PolarizabilityExplorer, i.e. the OOT Hamiltonian convention)
# plus frequency-independent remainders fixed by the static targets.
# ----------------------------------------------------------------------------
struct Response
    atom
    excited      # polarizability_model of ³P₁ F (F = 3/2, or J = 1 when I = 0)
    ground       # polarizability_model of ¹S₀
    rem_s::Float64; rem_t::Float64; rem_g::Float64
end
function Response(atom, p; two_f=3)
    e = PE.polarizability_model(3,two_f;atom); g = PE.polarizability_model(1,two_f==3 ? 1 : 0;atom)
    big = 1e12   # static limit: evaluate at a very long wavelength (nm)
    es = PE.polarizabilities(e,big); gs = PE.polarizabilities(g,big)
    Response(atom,e,g,p.static_P1-es.scalar/AU,p.static_P1T-es.tensor/AU,p.static_S0-gs.scalar/AU)
end
"""Polarizabilities in a.u. at vacuum wavelength `nm`: scalar, vector, tensor of ³P₁, scalar of ¹S₀."""
function pol(r::Response,nm;exclusion_hz=PE.DEFAULT_EXCLUSION_HZ)
    a = PE.polarizabilities(r.excited,nm;exclusion_hz); g = PE.polarizabilities(r.ground,nm;exclusion_hz)
    (s=a.scalar/AU+r.rem_s, v=a.vector/AU, t=a.tensor/AU+r.rem_t, g=g.scalar/AU+r.rem_g)
end

# Per-intermediate-manifold contributions (no remainders), from model terms.
function contributions(r::Response,nm)
    laser = 2π*C0*1e9/nm
    out = Dict{String,NTuple{3,Float64}}()
    for t in r.excited.terms
        resp = PE.even_response(t.omega,laser,PE.DEFAULT_EXCLUSION_HZ)
        lab = split(t.label," F′")[1]
        s,v,tt = get(out,lab,(0.,0.,0.))
        out[lab] = (s+t.scalar*resp/AU, v, tt+t.tensor*resp/AU)
    end
    # vector: per manifold via a one-line vector sum with the same signs as PE.vector_model
    for (lab,terms) in vector_terms_by_manifold(r.atom)
        v = PE.vector_polarizability([PE.VectorTerm(o,s) for (o,s) in terms],nm)/AU
        s,_,tt = get(out,lab,(0.,0.,0.)); out[lab] = (s,v,tt)
    end
    out
end
function vector_terms_by_manifold(atom; manifold=3, two_f=3)
    index = findfirst(s -> s.manifold_id==manifold && s.two_f==two_f && s.two_mf==two_f, atom.states)
    I = atom.two_i//2
    groups = Dict{String,Vector{Tuple{Float64,Float64}}}()
    for edge in atom.transitions
        abs(edge.q)==1 || continue
        up = edge.from_id==index; (up || edge.to_id==index) || continue
        line = atom.lines[edge.line_id]
        lo,hi = atom.states[edge.from_id],atom.states[edge.to_id]
        omega = line.freq + 2π*(hi.energy-lo.energy)
        d2 = PE.hyperfine_dipole2(line,lo,hi,I)*abs2(Float64(wigner3j(hi.two_f//2,1,lo.two_f//2,-hi.two_mf//2,edge.q,lo.two_mf//2)))
        other = up ? hi : lo
        lab = only(m.label for m in atom.manifolds if m.id==other.manifold_id)
        push!(get!(groups,lab,Tuple{Float64,Float64}[]),(up ? omega : -omega,(up ? edge.q : -edge.q)*d2))
    end
    groups
end

# ----------------------------------------------------------------------------
# Independent hyperfine-resolved second-order sum (written from scratch):
# α_q(m) = Σ_n |⟨n|d_q|a⟩|²/ħ(ω_na−ω) + |⟨n|d_{−q}|a⟩|²/ħ(ω_na+ω), with U = −α|ℰ|²/4.
# ----------------------------------------------------------------------------
function independent_pol(atom,nm; manifold=3, two_f=3)
    laser = 2π*C0*1e9/nm
    I = atom.two_i//2
    F = two_f//2
    man = only(m for m in atom.manifolds if m.id==manifold); J = man.two_j//2
    hfs(m,Fx) = 2π*AT.hyperfine_energy(m.A_hfs,0.,m.two_j,Int(2Fx),atom.two_i)
    alpha = Dict{Tuple{Int,Rational{Int}},Float64}()
    for q in -1:1, m in -F:F; alpha[(q,m)] = 0.0; end
    for line in atom.lines
        (line.from_manifold==manifold || line.to_manifold==manifold) || continue
        up = line.from_manifold==manifold
        other = only(x for x in atom.manifolds if x.id==(up ? line.to_manifold : line.from_manifold))
        Jn = other.two_j//2
        upper_two_j = up ? other.two_j : man.two_j
        dJ2 = 3π*EPS0*HBAR*C0^3*(upper_two_j+1)*line.decay_rate/line.freq^3
        for Fn in abs(Jn-I):(Jn+I)
            abs(Fn-F) <= 1 && !(Fn==0 && F==0) || continue
            dF2 = (2F+1)*(2Fn+1)*Float64(wigner6j(J,F,I,Fn,Jn,1))^2*dJ2
            wn = (up ? 1 : -1)*(line.freq + (up ? 1 : -1)*(hfs(other,Fn)-hfs(man,F)))
            for m in -F:F, q in -1:1
                acc = 0.0
                for (qq,sign) in ((q,1),(-q,-1)), mn in (m+qq,)
                    abs(mn) <= Fn || continue
                    c = Float64(wigner3j(Fn,1,F,-mn,qq,m))^2*dF2
                    acc += c/(HBAR*(sign==1 ? wn-laser : wn+laser))
                end
                alpha[(q,m)] += acc
            end
        end
    end
    s = sum(values(alpha))/(3*(2F+1))
    v = alpha[(1,F)] - alpha[(-1,F)]
    t = F >= 1 ? alpha[(0,F)] - s : 0.0
    (s=s/AU, v=v/AU, t=t/AU)
end

# ----------------------------------------------------------------------------
# Auxiliary scattering out of ³P₁(F=3/2), weak excitation, incoherent Lorentzian per
# resolved upper hyperfine level (same model as OOTAuxiliaryLoss.jl), with decay
# destinations from the upper level's partial rates.
# ----------------------------------------------------------------------------
const DESTINATIONS = (:P0,:P1,:P2,:P1s,:S0,:other)
destination(id) = id==2 ? :P0 : id==3 ? :P1 : id==4 ? :P2 : id==5 ? :P1s : id==1 ? :S0 : :other
struct Band
    upper::Int; Fu::Rational{Int}; omega::Float64; width::Float64
    D::NTuple{3,Matrix{ComplexF64}}          # ⟨F_u m_u|d_q|3/2 m⟩ (C m), q = −1,0,1
    branches::Dict{Symbol,Float64}
end
function bands(atom; P1F=3//2, remainder_dark=false)
    I = atom.two_i//2
    p1 = only(m for m in atom.manifolds if m.id==3)
    hfs(m,Fx) = 2π*AT.hyperfine_energy(m.A_hfs,0.,m.two_j,Int(2Fx),atom.two_i)
    out = Band[]
    for line in atom.lines
        line.from_manifold==3 || continue
        u = line.to_manifold
        um = only(m for m in atom.manifolds if m.id==u)
        decays = [l for l in atom.lines if l.to_manifold==u]
        width = sum(l.decay_rate for l in decays)
        br = Dict(k=>0.0 for k in DESTINATIONS)
        for l in decays; br[destination(l.from_manifold)] += l.decay_rate/width; end
        # ¹D₂: the ¹P₁ partial rate is the remainder 1/τ − A(³P₁) − A(³P₂); its true destination is not
        # measured (it may include 4f¹³5d6s² J=2 at 23189 cm⁻¹). remainder_dark=true makes it all dark.
        if remainder_dark && u == 12; br[:other] += br[:P1s]; br[:P1s] = 0.0; end
        # ¹P₁ cascade: returns to ¹S₀ except a small leak to ³D₁,₂ (→ ³P₀,₂ eventually)
        leak = br[:P1s]*PARAMETERS.leak_1P1
        br[:S0] += br[:P1s]-leak; br[:other] += leak; br[:P1s] = 0.0
        J, Ju = 1, um.two_j//2
        dJ2 = 3π*EPS0*HBAR*C0^3*(um.two_j+1)*line.decay_rate/line.freq^3
        for Fu in abs(Ju-I):(Ju+I)
            abs(Fu-P1F) <= 1 || continue
            dF = sqrt((2P1F+1)*(2Fu+1)*Float64(wigner6j(J,P1F,I,Fu,Ju,1))^2*dJ2)
            iszero(dF) && continue
            D = ntuple(k -> begin q = k-2
                    M = zeros(ComplexF64,Int(2Fu+1),Int(2P1F+1))
                    for (i,mu) in enumerate(Fu:-1:-Fu), (j,m) in enumerate(P1F:-1:-P1F)
                        M[i,j] = (-1)^Int(Fu-mu)*Float64(wigner3j(Fu,1,P1F,-mu,q,m))*dF
                    end; M end, 3)
            omega = line.freq + hfs(um,Fu) - hfs(p1,P1F)
            push!(out,Band(u,Fu,omega,width,D,br))
        end
    end
    out
end
"""Scattering-rate operators per unit intensity (s⁻¹ per W m⁻²) for q = −1,0,1 polarizations."""
function rate_operators(bs,nm; weight=b->1.0)
    laser = 2π*C0*1e9/nm
    pref = 2/(C0*EPS0*HBAR^2)
    W = [zeros(ComplexF64,4,4) for _ in 1:3]
    for b in bs, k in 1:3
        w = weight(b); iszero(w) && continue
        W[k] .+= w*pref*b.width/(b.width^2+4(laser-b.omega)^2) .* (b.D[k]'*b.D[k])
    end
    W
end
"""Unpolarized/sublevel-averaged rate per intensity, plus min/max over pure σ±/π and m eigenstates."""
function scattering(bs,nm; weight=b->1.0)
    W = rate_operators(bs,nm;weight)
    avg = real(sum(tr,W))/12
    ev = reduce(vcat,[eigvals(Hermitian(w)) for w in W])
    (avg=avg, lo=minimum(ev), hi=maximum(ev))
end
leak(dest) = b -> b.branches[dest]
dark(b) = b.branches[:P0]+b.branches[:P2]+b.branches[:other]

# ----------------------------------------------------------------------------
# Figures of merit and the fixed-gradient reference.
# The central fictitious-field gradient ∝ α_v·I·q with q = 2k sinθ ∝ 1/λ, so for
# fixed waist and crossing angle the spectroscopic gradient proxy is |α_v|/λ.
# Light-shift scales use the total central intensity I = 2P/(πw²) of the pairs.
# ----------------------------------------------------------------------------
const REF_NM = 1479.734
const REF_POWER = 51.5e-3
const WAIST = 200e-6
intensity(P) = 2P/(π*WAIST^2)
shift_hz(alpha_au,I) = alpha_au*AU*I/(2C0*EPS0*HPLANCK)    # |α| I/(2cε₀h)
gradient_proxy(a,nm) = abs(a.v)/nm
required_power(a,nm,ref) = REF_POWER*gradient_proxy(ref.a,REF_NM)/gradient_proxy(a,nm)

"""All quantities at one wavelength for a given response, bands and reference."""
function evaluate(r,bs,nm,ref)
    a = pol(r,nm)
    P = required_power(a,nm,ref); I = intensity(P)
    sc = scattering(bs,nm); p0 = scattering(bs,nm;weight=leak(:P0)).avg
    p2 = scattering(bs,nm;weight=leak(:P2)).avg; ot = scattering(bs,nm;weight=leak(:other)).avg
    dν = 10e6; ν = C0/(nm*1e-9)
    vp = pol(r,C0/(ν+dν)*1e9).v; vm = pol(r,C0/(ν-dν)*1e9).v
    sens = (vp-vm)/(2dν*1e-9)/a.v          # fractional change of α_v per GHz
    (; nm, a..., ds=a.s-a.g, P, I, R=sc.avg*I, Rlo=sc.lo*I, Rhi=sc.hi*I, RP0=p0*I, RP2=p2*I, Rother=ot*I,
       Rdark=(p0+p2+ot)*I, shift_ds=shift_hz(a.s-a.g,I), shift_t=shift_hz(a.t,I), shift_v=shift_hz(a.v,I),
       shift_g=shift_hz(a.g,I),
       per_I=sc.avg, dark_per_I=p0+p2+ot, sens)
end
reference(r) = (a=pol(r,REF_NM),)

# Perturbative-validity mask at the fixed-gradient power: within the 100 MHz exclusion,
# upper-state admixture Σ Ω²/4Δ² > 1 %, or ³P₁ light shift > 10 % of the detuning.
function masked(r,bs,nm,P)
    laser = 2π*C0*1e9/nm; I = intensity(P); E2 = 2I/(C0*EPS0)
    for b in bs
        Δ = laser-b.omega
        abs(Δ) < 2π*PE.DEFAULT_EXCLUSION_HZ && return true
        Ω2 = maximum(abs2,reduce(vcat,[vec(D) for D in b.D]))*E2/HBAR^2
        Ω2/(4Δ^2) > 0.01 && return true
    end
    a = pol(r,nm); shift = 2π*abs(shift_hz(abs(a.s)+abs(a.v)+abs(a.t),I))
    any(b -> shift > 0.1abs(laser-b.omega), bs)
end
