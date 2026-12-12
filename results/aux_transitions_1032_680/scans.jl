# Wavelength scans of the ³P₁ (F=3/2) and ¹S₀ polarizabilities, auxiliary scattering and
# fixed-gradient figures of merit around the 1032 nm (¹D₂) and 680 nm (³S₁) lines of ¹⁷¹Yb.
# Writes scan_<region>.csv and fig_<region>.png in this directory. No trajectory simulations.
include(joinpath(@__DIR__,"model.jl"))
using CairoMakie

const REGIONS = [("broad_1000_1100",1000.0,1100.0), ("broad_650_710",650.0,710.0),
                 ("fine_1030_1037",1030.0,1037.0), ("fine_679_681",679.0,681.0)]
const P = nominal()
const ATOM, INFO = extended_atom(P)
const R = Response(ATOM,P)
const BANDS = bands(ATOM)
const BANDS_DARK = bands(ATOM; remainder_dark=true)
const REF = reference(R)
const REFEVAL = evaluate(R,BANDS,REF_NM,REF)

const POLES_ALL = sort(unique(vcat([C0*1e9/(abs(t.omega)/2π) for t in R.excited.terms],
                                   [C0*1e9/(abs(t.omega)/2π) for t in R.ground.terms])))

"""Figures of merit normalized to 1479.734 nm (gradient proxy |α_v|/λ)."""
function merits(e)
    gp(x) = abs(x.v)/x.nm
    (fom_avps = (abs(e.v)/e.per_I)/(abs(REFEVAL.v)/REFEVAL.per_I),
     fom_gps  = (gp(e)/e.per_I)/(gp(REFEVAL)/REFEVAL.per_I),
     fom_gpl  = (gp(e)/e.dark_per_I)/(gp(REFEVAL)/REFEVAL.dark_per_I),
     fom_ds   = abs(e.shift_ds)/abs(REFEVAL.shift_ds),
     fom_t    = abs(e.shift_t)/abs(REFEVAL.shift_t),
     fom_P    = e.P/REF_POWER)
end

function grid(lo,hi)
    xs = PE.wavelength_grid(lo,hi,R.excited.terms,PE.DEFAULT_EXCLUSION_HZ)
    filter(x -> isfinite(pol(R,x).v), xs)
end

function scan(lo,hi)
    xs = grid(lo,hi)
    rows = map(xs) do nm
        e = evaluate(R,BANDS,nm,REF)
        dk = scattering(BANDS_DARK,nm;weight=dark).avg
        (; e..., merits(e)..., v_over_t=abs(e.v/e.t), v_over_ds=abs(e.v/e.ds),
           dark_per_I_upper=dk, Rdark_upper=dk*e.I, fom_gpl_upper=(abs(e.v)/nm/dk)/(abs(REFEVAL.v)/REF_NM/REFEVAL.dark_per_I),
           mask=masked(R,BANDS,nm,e.P))
    end
    xs, rows
end

const COLUMNS = [:nm,:s,:v,:t,:g,:ds,:v_over_t,:v_over_ds,:sens,:per_I,:dark_per_I,:dark_per_I_upper,
                 :P,:I,:R,:Rlo,:Rhi,:RP0,:RP2,:Rother,:Rdark,:Rdark_upper,
                 :shift_ds,:shift_t,:shift_v,:shift_g,:fom_avps,:fom_gps,:fom_gpl,:fom_gpl_upper,:fom_ds,:fom_t,:mask]
const HEADER = ["wavelength_nm","alpha_s_3P1_au","alpha_v_3P1_au","alpha_T_3P1_au","alpha_s_1S0_au","delta_alpha_s_au",
    "abs_v_over_T","abs_v_over_delta_s","dlnalpha_v_dnu_per_GHz","scatter_per_I_avg_s-1_per_W_m-2","dark_per_I","dark_per_I_upper_bound",
    "required_power_W","central_intensity_W_m-2","scatter_s-1_avg","scatter_s-1_min","scatter_s-1_max",
    "leak_3P0_s-1","leak_3P2_s-1","leak_other_s-1","leak_dark_total_s-1","leak_dark_upper_bound_s-1",
    "diff_scalar_shift_Hz","tensor_shift_Hz","vector_shift_Hz","ground_scalar_shift_Hz",
    "fom_alpha_v_per_scatter","fom_gradient_per_scatter","fom_gradient_per_dark_leak","fom_gradient_per_dark_leak_upper",
    "fom_diff_scalar_at_fixed_gradient","fom_tensor_at_fixed_gradient","pert_theory_masked"]

function write_csv(path,rows)
    open(path,"w") do io
        println(io,join(HEADER,","))
        for r in rows
            println(io,join([c==:mask ? string(Int(r[c])) : @sprintf("%.10g",r[c]) for c in COLUMNS],","))
        end
    end
end

# ---------------------------------------------------------------- plotting
nanif(x,ok) = ok ? x : NaN
posonly(v) = [x > 0 && isfinite(x) ? x : NaN for x in v]
function decorate!(ax,lo,hi,rows,xs)
    poles = filter(p -> lo<=p<=hi, POLES_ALL)
    vlines!(ax,poles;color=(:gray40,0.6),linestyle=:dash,linewidth=0.8)
    # shade perturbatively unreliable regions at the fixed-gradient power
    m = [r.mask for r in rows]
    k = 1
    while k <= length(xs)
        if m[k]; j = k; while j < length(xs) && m[j+1]; j += 1; end
            vspan!(ax,xs[max(k-1,1)],xs[min(j+1,end)];color=(:orange,0.18)); k = j+1
        else k += 1 end
    end
    xlims!(ax,lo,hi)
end
function crossings(xs,rows,f)
    PE.zero_crossings(xs,x -> f(x),POLES_ALL)
end
function figure(name,lo,hi,xs,rows)
    fig = Figure(size=(1900,1650),fontsize=14)
    Label(fig[0,1:3],"¹⁷¹Yb ³P₁ (F = 3/2) response and auxiliary figures of merit, $(lo)–$(hi) nm  ·  adopted parameters (⟨³P₁‖d‖¹D₂⟩ = $(P.me_P1_D2s))";
          fontsize=20,font=:bold)
    xl = "Vacuum wavelength (nm)"
    th = 10^floor(log10(max(1.0,minimum(abs(r.v) for r in rows))))   # symlog linear threshold
    sl = Makie.Symlog10(th)
    col(sym) = [r[sym] for r in rows]
    # tune-outs / zero crossings (computed from the polarizability functions)
    zv = crossings(xs,rows,x -> pol(R,x).v); zt = crossings(xs,rows,x -> pol(R,x).t)
    zs = crossings(xs,rows,x -> pol(R,x).s); zds = crossings(xs,rows,x -> (a=pol(R,x); a.s-a.g))
    zg = crossings(xs,rows,x -> pol(R,x).g)
    # (1) ³P₁ αs, αv, αT
    ax1 = Axis(fig[1,1];title="³P₁ F=3/2: signed αs, αv, αT (a.u.)",xlabel=xl,yscale=sl)
    for (sym,lab,c) in ((:s,"αs",:royalblue),(:v,"αv",:firebrick),(:t,"αT",:forestgreen))
        lines!(ax1,xs,col(sym);color=c,label=lab,linewidth=1.8)
    end
    scatter!(ax1,zv,zero(zv);color=:firebrick,marker=:xcross,markersize=12,label="αv = 0")
    scatter!(ax1,zt,zero(zt);color=:forestgreen,marker=:diamond,markersize=10,label="αT = 0")
    scatter!(ax1,zs,zero(zs);color=:royalblue,marker=:circle,markersize=9,label="αs = 0 (tune-out)")
    hlines!(ax1,[0];color=:gray70); axislegend(ax1;position=:lt,framevisible=false,labelsize=11)
    # (2) ground αs
    ax2 = Axis(fig[1,2];title="¹S₀ F=1/2: αs (a.u.)",xlabel=xl)
    lines!(ax2,xs,col(:g);color=:black,linewidth=1.8)
    scatter!(ax2,zg,zero(zg);color=:black,marker=:xcross,markersize=12)
    # (3) differential scalar
    ax3 = Axis(fig[1,3];title="Differential scalar αs(³P₁) − αs(¹S₀) (a.u.)",xlabel=xl,yscale=sl)
    lines!(ax3,xs,col(:ds);color=:purple,linewidth=1.8); hlines!(ax3,[0];color=:gray70)
    scatter!(ax3,zds,zero(zds);color=:purple,marker=:star5,markersize=13,label="scalar magic")
    isempty(zds) || axislegend(ax3;position=:lt,framevisible=false)
    # (4) |αv/αT|, |αv/Δαs|
    ax4 = Axis(fig[2,1];title="|αv/αT| and |αv/Δαs|",xlabel=xl,yscale=log10)
    lines!(ax4,xs,posonly(col(:v_over_t));color=:darkorange,label="|αv/αT|",linewidth=1.8)
    lines!(ax4,xs,posonly(col(:v_over_ds));color=:teal,label="|αv/Δαs|",linewidth=1.8)
    hlines!(ax4,[abs(REFEVAL.v/REFEVAL.t),abs(REFEVAL.v/REFEVAL.ds)];color=[:darkorange,:teal],linestyle=:dot)
    axislegend(ax4;position=:lt,framevisible=false,labelsize=11)
    # (5) per-intermediate contributions to αv
    ax5 = Axis(fig[2,2];title="Per-intermediate contributions to αv (a.u.)",xlabel=xl,yscale=sl)
    contrib = [contributions(R,x) for x in xs]
    labs = collect(keys(contrib[1]))
    big = sort(labs;by=l -> -maximum(abs(c[l][2]) for c in contrib if haskey(c,l)))[1:min(6,length(labs))]
    for (k,l) in enumerate(big)
        lines!(ax5,xs,[get(c,l,(0.,NaN,0.))[2] for c in contrib];label=l,linewidth=1.5,color=Makie.wong_colors()[k])
    end
    lines!(ax5,xs,[sum(v[2] for (lab,v) in c if lab ∉ big) for c in contrib];label="all others",color=:gray50,linewidth=1.2)
    axislegend(ax5;position=:lt,framevisible=false,labelsize=10)
    # (6) fractional sensitivity of αv to the auxiliary frequency
    ax6 = Axis(fig[2,3];title="(1/αv) ∂αv/∂ν  (per GHz)",xlabel=xl,yscale=Makie.Symlog10(1e-4))
    lines!(ax6,xs,col(:sens);color=:brown,linewidth=1.8); hlines!(ax6,[0];color=:gray70)
    # (7) scattering and leakage per unit intensity, conditional on ³P₁ occupation
    ax7 = Axis(fig[3,1];title="Aux scattering per intensity from ³P₁ (s⁻¹ per W m⁻²)",xlabel=xl,yscale=log10)
    W = [scattering(BANDS,x) for x in xs]
    band!(ax7,xs,posonly([w.lo for w in W]),posonly([w.hi for w in W]);color=(:gray,0.25),label="range over m, σ±/π")
    lines!(ax7,xs,posonly(col(:per_I));color=:black,label="unpolarized average",linewidth=1.8)
    lines!(ax7,xs,posonly([scattering(BANDS,x;weight=leak(:P0)).avg for x in xs]);color=:goldenrod,label="→ ³P₀")
    lines!(ax7,xs,posonly([scattering(BANDS,x;weight=leak(:P2)).avg for x in xs]);color=:crimson,label="→ ³P₂")
    lines!(ax7,xs,posonly(col(:dark_per_I_upper));color=:crimson,linestyle=:dash,label="dark, ¹D₂ remainder dark")
    axislegend(ax7;position=:lt,framevisible=false,labelsize=10)
    # (8) figures of merit normalized to 1479.734 nm
    ax8 = Axis(fig[3,2];title="Figures of merit ÷ 1479.734 nm value",xlabel=xl,yscale=log10)
    for (sym,lab,c,ls) in ((:fom_avps,"αv per scattering",:gray30,:solid),(:fom_gps,"gradient per scattering",:black,:solid),
                           (:fom_gpl,"gradient per dark leak",:crimson,:solid),(:fom_gpl_upper,"… remainder dark",:crimson,:dash))
        lines!(ax8,xs,posonly(col(sym));color=c,linestyle=ls,label=lab,linewidth=1.6)
    end
    hlines!(ax8,[1];color=:gray60,linestyle=:dot); axislegend(ax8;position=:lt,framevisible=false,labelsize=10)
    # (9) at fixed gradient: power and shifts
    ax9 = Axis(fig[3,3];title="At the 1479.734 nm gradient (51.5 mW, 200 µm, 10 mrad)",xlabel=xl,yscale=log10)
    lines!(ax9,xs,posonly(col(:P));color=:black,label="required power (W)",linewidth=1.8)
    lines!(ax9,xs,posonly(abs.(col(:shift_ds))./1e6);color=:purple,label="|Δαs shift| (MHz)")
    lines!(ax9,xs,posonly(abs.(col(:shift_t))./1e6);color=:forestgreen,label="|αT shift| (MHz)")
    lines!(ax9,xs,posonly(abs.(col(:shift_g))./1e6);color=:gray40,linestyle=:dash,label="|¹S₀ shift| (MHz)")
    hlines!(ax9,[REF_POWER];color=:black,linestyle=:dot)
    axislegend(ax9;position=:lt,framevisible=false,labelsize=10)
    for ax in (ax1,ax2,ax3,ax4,ax5,ax6,ax7,ax8,ax9); decorate!(ax,lo,hi,rows,xs); end
    Label(fig[4,1:3],"Dashed grey: hyperfine-resolved resonances (100 MHz excluded each side). Orange shading: perturbation theory unreliable at the fixed-gradient power " *
          "(upper-state admixture > 1 % or ³P₁ light shift > 10 % of detuning). Signed-log axes are linear within ±$(th) a.u. (polarizabilities) and ±1e-4 GHz⁻¹ (sensitivity). " *
          "Scattering is per ³P₁ atom (multiply by the ³P₁ occupation for a per-atom rate). Dotted lines: 1479.734 nm values.";fontsize=12,tellwidth=false,word_wrap=true)
    path = joinpath(@__DIR__,"fig_$name.png")
    save(path,fig;px_per_unit=2); println(path)
    (; zv,zt,zs,zds,zg)
end

if abspath(PROGRAM_FILE) == @__FILE__
    @printf("reference 1479.734 nm: αv %.4g a.u., scatter %.3g s⁻¹ per ³P₁ atom, dark %.3g s⁻¹, Δαs shift %.4g Hz, αT shift %.4g Hz\n",
            REFEVAL.v,REFEVAL.R,REFEVAL.Rdark,REFEVAL.shift_ds,REFEVAL.shift_t)
    open(joinpath(@__DIR__,"zero_crossings.txt"),"w") do io
        for (name,lo,hi) in REGIONS
            xs,rows = scan(lo,hi)
            write_csv(joinpath(@__DIR__,"scan_$name.csv"),rows)
            z = figure(name,lo,hi,xs,rows)
            println(io,"[$name]")
            for (k,lab) in ((:zv,"alpha_v = 0"),(:zt,"alpha_T = 0"),(:zs,"alpha_s(3P1) = 0 (tune-out)"),
                            (:zds,"alpha_s(3P1) = alpha_s(1S0) (scalar magic)"),(:zg,"alpha_s(1S0) = 0"))
                println(io,"  $lab: ",join([@sprintf("%.4f",x) for x in z[k]],", "))
            end
            poles = filter(p -> lo<=p<=hi, POLES_ALL)
            println(io,"  resonances: ",join([@sprintf("%.4f",x) for x in poles],", "))
            @printf("%s: %d points, %d masked\n",name,length(xs),count(r -> r.mask,rows))
        end
    end
end
