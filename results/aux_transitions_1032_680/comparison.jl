# Fixed-gradient comparison against 1479.734 nm (51.5 mW, 200 µm waist, 10 mrad crossing):
# for each side of each new line and each power limit, the farthest detuning (contiguous from the
# line) at which the required power is ≤ limit and perturbation theory holds; plus the summary
# table against 1479.734 and 1538.977 nm, with Monte-Carlo (200 samples) uncertainties.
include(joinpath(@__DIR__,"model.jl"))
using Statistics
const P = nominal(); const ATOM,_ = extended_atom(P); const R = Response(ATOM,P)
const BANDS = bands(ATOM); const BANDS_DARK = bands(ATOM; remainder_dark=true); const REF = reference(R)
const LIMITS = [0.1,0.5,1.0,5.0,10.0,20.0,50.0]
const GHZ = 1e9

poles(u) = sort([2π*C0*1e9/b.omega for b in BANDS if b.upper==u])
detuning_ghz(nm,u) = (ν = C0/(nm*1e-9); ps = [b.omega/2π for b in BANDS if b.upper==u];
                      i = argmin(abs.(ν .- ps)); (ν-ps[i])/GHZ)      # from nearest hyperfine resonance

"""Walk outward from the line on one side (0.2 GHz to `span` nm away). Return the farthest wavelength of the
first contiguous stretch where P ≤ limit, the sign of αv stays that of the stretch's start, and perturbation
theory holds; `edge=true` if the stretch reaches the end of the span (the limit is then not binding)."""
function farthest(u,side,limit; span=70.0)
    ps = poles(u); start = side==:red ? ps[end] : ps[1]; s = side==:red ? 1 : -1
    ν0 = C0/(start*1e-9); offmax = abs(ν0 - C0/((start+s*span)*1e-9))/GHZ
    best = NaN; sgn = 0; edge = true
    for off in exp.(range(log(0.2),log(offmax),length=3000))
        nm = C0/(ν0 - s*off*GHZ)*1e9
        a = pol(R,nm); Preq = isfinite(a.v) ? required_power(a,nm,REF) : Inf
        ok = Preq <= limit && !masked(R,BANDS,nm,Preq) && (sgn == 0 || sign(a.v) == sgn)
        if ok; sgn == 0 && (sgn = sign(a.v)); best = nm
        elseif sgn != 0; edge = false; break end
    end
    isnan(best) && (edge = false)
    (nm=best, edge)
end
function row(nm; label="")
    e = evaluate(R,BANDS,nm,REF); dk = scattering(BANDS_DARK,nm;weight=dark).avg*e.I
    (; label, e..., Rdark_upper=dk)
end
"""MC spread of the main metrics at a fixed detuning from the (re-sampled) line, adopted parameters."""
function mc(nm,u; n=200, rng=MersenneTwister(11))
    Δ = u==0 ? 0.0 : detuning_ghz(nm,u)
    out = map(1:n) do _
        q = sample_parameters(rng); at,_ = extended_atom(q); r = Response(at,q); bs = bands(at)
        x = nm
        if u != 0   # keep the detuning from the nearest resonance fixed (line positions from NIST)
            ps = [b.omega/2π for b in bs if b.upper==u]; ν0 = ps[argmin(abs.(C0/(nm*1e-9) .- ps))]
            x = C0/(ν0+Δ*GHZ)*1e9
        end
        e = evaluate(r,bs,x,reference(r)); (P=e.P,R=e.R,Rdark=e.Rdark,ds=e.shift_ds,t=e.shift_t)
    end
    Dict(k => (median(getfield.(out,k)), std(getfield.(out,k))) for k in (:P,:R,:Rdark,:ds,:t))
end

fmt(x) = abs(x) >= 1e4 || (abs(x) < 1e-2 && x != 0) ? @sprintf("%.2e",x) : @sprintf("%.3g",x)
if abspath(PROGRAM_FILE) == @__FILE__
    ref = row(REF_NM)
    io = open(joinpath(@__DIR__,"fixed_gradient_table.md"),"w")
    hdr = "| line | side | P limit (W) | λ (nm) | Δ (GHz) | αv (a.u.) | P (W) | scatter (s⁻¹) [min,max] | ³P₀ (s⁻¹) | ³P₂ (s⁻¹) | dark (s⁻¹) | dark, ¹D₂ remainder dark | Δαs shift (kHz) | αT shift (kHz) | ¹S₀ shift (kHz) | (1/αv)∂αv/∂ν (GHz⁻¹) |"
    println(io,"Rates are per ³P₁ atom (conditional on ³P₁ occupation). Reference 1479.734 nm: P = 51.5 mW, scatter $(fmt(ref.R)) s⁻¹, dark $(fmt(ref.Rdark)) s⁻¹.\n")
    println(io,hdr); println(io,"|"*repeat("---|",16))
    csv = open(joinpath(@__DIR__,"fixed_gradient_table.csv"),"w")
    println(csv,"line,side,power_limit_W,wavelength_nm,detuning_GHz,alpha_v_au,power_W,scatter_s-1,scatter_min,scatter_max,leak_3P0,leak_3P2,leak_dark,leak_dark_upper,diff_scalar_shift_Hz,tensor_shift_Hz,ground_shift_Hz,sens_per_GHz")
    for (u,name) in ((12,"¹D₂ 1032 nm"),(9,"³S₁ 680 nm")), side in (:red,:blue), L in LIMITS
        f = farthest(u,side,L); nm = f.nm
        if isnan(nm); println(io,"| $name | $side | $L | — (not reachable) |"*repeat(" |",12)); continue; end
        e = row(nm); Δ = detuning_ghz(nm,u)
        println(io,"| $name | $side | $L | $(@sprintf("%.4f",nm))$(f.edge ? " (scan edge)" : "") | $(fmt(Δ)) | $(fmt(e.v)) | $(fmt(e.P)) | $(fmt(e.R)) [$(fmt(e.Rlo)), $(fmt(e.Rhi))] | $(fmt(e.RP0)) | $(fmt(e.RP2)) | $(fmt(e.Rdark)) | $(fmt(e.Rdark_upper)) | $(fmt(e.shift_ds/1e3)) | $(fmt(e.shift_t/1e3)) | $(fmt(e.shift_g/1e3)) | $(fmt(e.sens)) |")
        println(csv,join([name,side,L,nm,Δ,e.v,e.P,e.R,e.Rlo,e.Rhi,e.RP0,e.RP2,e.Rdark,e.Rdark_upper,e.shift_ds,e.shift_t,e.shift_g,e.sens],","))
    end
    close(csv)
    # Summary table: references plus representative candidates (1 W and 10 W on each side of ¹D₂; 1 W blue/red of ³S₁)
    cands = [(REF_NM,0,"1479.734 nm (default)"),(1538.977,0,"1538.977 nm (³D₁ blue, matched αv)"),
             (farthest(12,:red,1.0).nm,12,"¹D₂ red, ≤1 W"),(farthest(12,:red,0.1).nm,12,"¹D₂ red, ≤0.1 W"),(farthest(12,:blue,1.0).nm,12,"¹D₂ blue, ≤1 W"),
             (farthest(12,:red,10.0).nm,12,"¹D₂ red, ≤10 W"),(farthest(12,:blue,10.0).nm,12,"¹D₂ blue, ≤10 W"),
             (farthest(9,:red,1.0).nm,9,"³S₁ red, ≤1 W"),(farthest(9,:blue,1.0).nm,9,"³S₁ blue, ≤1 W")]
    println(io,"\n## Summary at the 1479.734 nm gradient (median ± σ over 200 parameter samples)\n")
    println(io,"| point | λ (nm) | P (W) | scatter (s⁻¹) | dark leak (s⁻¹) | dark, ¹D₂ remainder dark | gradient/scatter ÷ ref | gradient/dark ÷ ref | Δαs shift (kHz) | αT shift (kHz) | ¹S₀ shift (kHz) | \\|αv/αT\\| | (1/αv)∂αv/∂ν (GHz⁻¹) |")
    println(io,"|"*repeat("---|",13))
    for (nm,u,lab) in cands
        isnan(nm) && continue
        e = row(nm); m = mc(nm,u)
        pm(k,s=1) = "$(fmt(m[k][1]*s)) ± $(fmt(m[k][2]*s))"
        gps = (abs(e.v)/nm/e.per_I)/(abs(ref.v)/REF_NM/ref.per_I); gpl = (abs(e.v)/nm/e.dark_per_I)/(abs(ref.v)/REF_NM/ref.dark_per_I)
        println(io,"| $lab | $(@sprintf("%.4f",nm)) | $(pm(:P)) | $(pm(:R)) | $(pm(:Rdark)) | $(fmt(e.Rdark_upper)) | $(fmt(gps)) | $(fmt(gpl)) | $(pm(:ds,1e-3)) | $(pm(:t,1e-3)) | $(fmt(e.shift_g/1e3)) | $(fmt(abs(e.v/e.t))) | $(fmt(e.sens)) |")
    end
    close(io)
    print(read(joinpath(@__DIR__,"fixed_gradient_table.md"),String))
end
