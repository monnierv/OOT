if !isdefined(@__MODULE__, :Atom)
    include(joinpath(@__DIR__, "Atom.jl"))
end
if !isdefined(@__MODULE__, :OpticalPhysics)
    include(joinpath(@__DIR__, "OpticalPhysics.jl"))
end

module PolarizabilityExplorer

using ..Atom
using ..OpticalPhysics: C0, HPLANCK
using WignerSymbols: wigner3j, wigner6j
using CairoMakie
using Printf

export vector_model, vector_polarizability, polarizability_model, polarizabilities, pi_polarizability, plot_explorer

const EPS0 = 8.8541878128e-12
const HBAR = HPLANCK / (2π)
const AU_POLARIZABILITY = 1.648777274e-41
const DEFAULT_EXCLUSION_HZ = 100e6

struct VectorTerm
    omega::Float64
    strength::Float64
end

function hyperfine_dipole2(line, lower, upper, I)
    jl, ju = lower.two_j // 2, upper.two_j // 2
    fl, fu = lower.two_f // 2, upper.two_f // 2
    fine = 3π * EPS0 * HBAR * C0^3 * (2ju+1) * line.decay_rate / line.freq^3
    return fine * (2fl+1) * (2fu+1) * abs2(Float64(wigner6j(jl, ju, 1, fu, fl, I)))
end

"""
    vector_model(manifold_id, two_f; atom=YB171)

Precompute the signed transition frequencies and helicity-strength differences
for the stretched state. Use the recorded partial Einstein A of each E1 line.
Both higher and lower intermediate states contribute.
"""
function vector_model(manifold_id, two_f; atom=YB171)
    index = findfirst(s -> s.manifold_id == manifold_id &&
                          s.two_f == two_f && s.two_mf == two_f, atom.states)
    isnothing(index) && throw(ArgumentError("hyperfine level not found"))
    terms = Dict{Float64,Float64}()
    nuclear_spin = atom.two_i // 2
    for edge in atom.transitions
        abs(edge.q) == 1 || continue
        upward = edge.from_id == index
        (upward || edge.to_id == index) || continue
        line = atom.lines[edge.line_id]
        line.decay_rate > 0 || continue
        lower, upper = atom.states[edge.from_id], atom.states[edge.to_id]
        fl, fu = lower.two_f // 2, upper.two_f // 2
        ml, mu = lower.two_mf // 2, upper.two_mf // 2
        omega = line.freq + 2π * (upper.energy - lower.energy)

        hyperfine_d2 = hyperfine_dipole2(line, lower, upper, nuclear_spin)
        d2 = hyperfine_d2 * abs2(Float64(wigner3j(fu, 1, fl, -mu, edge.q, ml)))
        signed_omega = upward ? omega : -omega
        q = upward ? edge.q : -edge.q
        terms[signed_omega] = get(terms, signed_omega, 0.0) + q * d2
    end
    return [VectorTerm(omega, strength) for (omega, strength) in sort!(collect(terms); by=first)
            if !iszero(strength)]
end

"""
    vector_polarizability(model, wavelength_nm; exclusion_hz=100e6)

Return the real vector polarizability in SI (C² m²/J). The sign is defined
as the σ⁺ minus σ⁻ response of the stretched mF=+F state, with optical
energy U = -I α/(2 c ε₀). Return NaN near a resonance.
"""
function vector_polarizability(model, wavelength_nm; exclusion_hz=DEFAULT_EXCLUSION_HZ)
    isfinite(wavelength_nm) && wavelength_nm > 0 ||
        throw(ArgumentError("wavelength must be finite and positive"))
    isfinite(exclusion_hz) && exclusion_hz >= 0 ||
        throw(ArgumentError("resonance exclusion must be finite and nonnegative"))
    laser = 2π * C0 * 1e9 / wavelength_nm
    cutoff = 2π * exclusion_hz
    result = 0.0
    for term in model
        gap = abs(term.omega) - laser
        abs(gap) <= max(cutoff, 2eps(laser)) && return NaN
        # The counter-rotating term reverses helicity, so the vector response
        # has the difference of the two denominators (Le Kien et al., Eq. 11).
        # https://arxiv.org/abs/1211.2673
        result += term.strength * (2laser / (gap * (abs(term.omega) + laser))) / HBAR
    end
    return result
end

function polarizability_model(manifold, two_f; atom=YB171)
    vector = vector_model(manifold, two_f; atom)
    F = two_f // 2
    seen = Set{Tuple{Int32,Int8,Int8}}()
    terms = NamedTuple[]
    for edge in atom.transitions
        line = atom.lines[edge.line_id]
        line.decay_rate > 0 || continue
        lower, upper = atom.states[edge.from_id], atom.states[edge.to_id]
        up = lower.manifold_id == manifold && lower.two_f == two_f
        down = upper.manifold_id == manifold && upper.two_f == two_f
        (up || down) || continue
        key = (line.id, lower.two_f, upper.two_f)
        key in seen && continue
        push!(seen,key)
        other = up ? upper : lower
        Fp = other.two_f // 2
        omega = (up ? 1 : -1) * (line.freq + 2π*(upper.energy-lower.energy))
        d2 = hyperfine_dipole2(line, lower, upper, atom.two_i // 2)
        scalar = d2 / (3*(2F+1))
        # Rank-2 recoupling in the convention where stretched π has αs + αt.
        tensor = F < 1 ? 0.0 : (-1)^Int(F+Fp) * d2 *
            sqrt(10F*(2F-1)/(3*(F+1)*(2F+1)*(2F+3))) *
            Float64(wigner6j(1,1,2,F,F,Fp))
        label = "$(only(m.label for m in atom.manifolds if m.id == other.manifold_id)) F′=$Fp"
        push!(terms,(; omega,d2,Fp,scalar,tensor,label,line_id=line.id))
    end
    return (; F,terms=Tuple(terms),vector)
end

function even_response(omega, laser, exclusion_hz)
    gap = abs(omega)-laser
    abs(gap) <= max(2π*exclusion_hz,2eps(laser)) && return NaN
    return 2omega / (HBAR*gap*(abs(omega)+laser))
end

function polarizabilities(model, wavelength_nm; exclusion_hz=DEFAULT_EXCLUSION_HZ)
    vector = vector_polarizability(model.vector,wavelength_nm;exclusion_hz)
    laser = 2π*C0*1e9/wavelength_nm
    values = map(t -> even_response(t.omega,laser,exclusion_hz),model.terms)
    scalar = sum(t.scalar*r for (t,r) in zip(model.terms,values))
    tensor = model.F < 1 ? 0.0 : sum(t.tensor*r for (t,r) in zip(model.terms,values))
    return (; scalar,vector,tensor)
end

"""Independent π-polarized sum over state-resolved dipole strengths (SI)."""
function pi_polarizability(model,m,wavelength_nm;exclusion_hz=DEFAULT_EXCLUSION_HZ)
    F = model.F
    abs(m) <= F && isinteger(F-m) || throw(ArgumentError("invalid mF"))
    laser = 2π*C0*1e9/wavelength_nm
    return sum(model.terms) do t
        abs(m) > t.Fp && return 0.0
        weight = abs2(Float64(wigner3j(t.Fp,1,F,-m,0,m)))
        iszero(weight) ? 0.0 : t.d2*weight*even_response(t.omega,laser,exclusion_hz)
    end
end

tensor_factor(F,m) = F < 1 ? 0.0 : (3m^2-F*(F+1))/(F*(2F-1))
ratio(a,b) = iszero(b) ? NaN : a/b

function zero_crossings(xs,f,poles)
    ys = f.(xs)
    roots = Float64[]
    for i in 1:length(xs)-1
        a,b = xs[i],xs[i+1]
        fa,fb = ys[i],ys[i+1]
        all(isfinite,(fa,fb)) && signbit(fa) != signbit(fb) || continue
        any(p -> a<=p<=b,poles) && continue
        for _ in 1:32
            m = (a+b)/2
            fm = f(m)
            if signbit(fm)==signbit(fa)
                a=m
            else
                b=m
            end
        end
        push!(roots,(a+b)/2)
    end
    return roots
end

function wavelength_grid(lo, hi, model, exclusion_hz)
    grid = collect(range(lo, hi; length=3001))
    for term in model
        resonance = abs(term.omega) / (2π)
        pole = C0 * 1e9 / resonance
        lo <= pole <= hi || continue
        push!(grid, pole)
        first_offset = max(exclusion_hz, 1.0)
        for offset in first_offset .* (1.015 .^ (0:400)), sign in (-1, 1)
            frequency = resonance + sign * offset
            frequency > 0 || continue
            wavelength = C0 * 1e9 / frequency
            lo <= wavelength <= hi && push!(grid, wavelength)
        end
    end
    return sort!(unique!(grid))
end

const LEVELS = [("¹S₀  F=1/2", (1,1)), ("³P₀  F=1/2", (2,1)),
                ("³P₁  F=1/2", (3,1)), ("³P₁  F=3/2", (3,3)),
                ("³P₂  F=3/2", (4,3)), ("³P₂  F=5/2", (4,5))]

function numeric_fields(box,n)
    values = parse.(Float64,strip.(split(box.displayed_string[], ',')))
    length(values)==n && all(isfinite,values) || throw(ArgumentError("expected $n finite values"))
    return values
end

function plot_explorer()
    figure = Figure(size=(1270, 920))
    controls = GridLayout(figure[1,1])
    level = Menu(controls[1,1]; options=LEVELS, default="³P₁  F=3/2")
    view = Menu(controls[1,2]; options=[("Components",:components),("Tensor / vector",:ratio),
                ("OOT strengths",:oot),("OOT tensor ratios",:oot_ratio)], default="Components")
    units = Menu(controls[1,3]; options=[("Atomic units",:au),("SI",:si)], default="Atomic units")
    Label(controls[1,4],"Range (nm)")
    bounds = Textbox(controls[1,5]; stored_string="350, 2200",width=110)
    Label(controls[1,6],"Probe (nm)")
    probe = Textbox(controls[1,7]; stored_string="1000",width=70)
    apply = Button(controls[1,8]; label="Apply")
    Label(controls[2,1],"Exclude ±MHz")
    exclusion = Textbox(controls[2,2]; stored_string="100",width=90)
    Label(controls[2,3],"θᵦ (rad)")
    angle = Textbox(controls[2,4]; stored_string="0.01",width=80)
    Label(controls[2,5:6],"Stark probe (W/m², helicity, π fraction)")
    stark = Textbox(controls[2,7:8]; stored_string="1, 0, 1",width=120)
    Label(controls[3,1:5],"OOT filter (a.u. except ratio)   min |αᵥ,e|, max |αₜ,e/αᵥ,e|, max |αᵥ,g|, max |Δαₛ|")
    criteria = Textbox(controls[3,6:8]; stored_string="100, 0.1, 1, 20",width=170)
    axis = Axis(figure[2,1]; xlabel="Vacuum wavelength (nm)", title="¹⁷¹Yb dynamic polarizability",
                yscale=Makie.Symlog10(1e-5))
    curves = [Observable(Point2d[]) for _ in 1:3]
    colors = [:steelblue,:firebrick,:darkgreen]
    for (curve,color) in zip(curves,colors)
        lines!(axis,curve; color,linewidth=2)
    end
    resonances = Observable([0.0])
    probe_line = Observable([1000.0])
    zeros_by_curve = [Observable(Point2d[]) for _ in 1:3]
    vlines!(axis,resonances; xautolimits=false, color=(:gray,0.5),linestyle=:dash)
    vlines!(axis,probe_line; xautolimits=false, color=:orange)
    hlines!(axis,[0.0]; color=(:gray,0.5))
    for (points,color) in zip(zeros_by_curve,colors)
        scatter!(axis,points;color,markersize=8)
    end
    candidates = Observable(Point2d[])
    scatter!(axis,candidates;color=:purple,markersize=4)
    status = Label(figure[3,1],"";tellwidth=false,halign=:left)
    details = GridLayout(figure[4,1])
    contributions = Label(details[1,1],"";tellwidth=false,halign=:left,fontsize=13)
    sublevels = Label(details[1,2],"";tellwidth=false,halign=:left,fontsize=13)
    Label(figure[5,1],"Dashed lines: recorded E1 resonances. Dots: zeros or OOT candidates. Missing lines and linewidths limit predictions near resonance.";
          tellwidth=false,fontsize=13)
    ground, excited = polarizability_model(1,1), polarizability_model(3,3)

    function refresh()
        try
            lo,hi = numeric_fields(bounds,2)
            lo > 0 && hi > lo || throw(ArgumentError("enter increasing positive wavelength bounds"))
            wavelength = only(numeric_fields(probe,1))
            cutoff = only(numeric_fields(exclusion,1))*1e6
            theta = only(numeric_fields(angle,1))
            0 < theta <= π/2 || throw(ArgumentError("θᵦ must lie in (0, π/2]"))
            intensity, helicity, pi_fraction = numeric_fields(stark,3)
            intensity >= 0 && 0 <= pi_fraction <= 1 && abs(helicity) <= 1-pi_fraction ||
                throw(ArgumentError("require I ≥ 0, π fraction in [0,1], and |helicity| ≤ 1 − π fraction"))
            min_v,max_t,max_g,max_ds = numeric_fields(criteria,4) .* (AU_POLARIZABILITY,1,AU_POLARIZABILITY,AU_POLARIZABILITY)
            model = polarizability_model(level.selection[]...)
            mode = view.selection[]
            eval_at(m,x) = polarizabilities(m,x;exclusion_hz=cutoff)
            value = eval_at(model,wavelength)
            oot = mode in (:oot,:oot_ratio)
            terms = oot ? (ground.terms...,excited.terms...) : model.terms
            poles = sort!(unique!([2π*C0*1e9/abs(t.omega) for t in terms]))
            samples = wavelength_grid(lo,hi,terms,cutoff)
            scale = AU_POLARIZABILITY
            dimless = mode in (:ratio,:oot_ratio)
            si_ticks = !dimless && units.selection[] === :si
            axis.ytickformat[] = vals -> [@sprintf("%.3g",v*(si_ticks ? AU_POLARIZABILITY : 1.0)) for v in vals]
            axis.ylabel[] = dimless ? "Polarizability ratio" :
                units.selection[] === :au ? "Polarizability (a.u.)" : "Polarizability (C²·m²/J)"
            function response(x)
                if oot
                    g,e = eval_at(ground,x),eval_at(excited,x)
                    return mode === :oot ? (abs(e.vector),abs(g.vector),abs(e.scalar-g.scalar)) ./ scale :
                        (abs(ratio(e.tensor,e.vector)),abs(ratio(e.tensor,e.vector))/sin(theta))
                end
                a = eval_at(model,x)
                return mode === :components ? (a.scalar,a.vector,a.tensor) ./ scale : (ratio(a.tensor,a.vector),)
            end
            if dimless
                numerator_level = mode === :oot_ratio ? excited : model
                singularities = zero_crossings(samples,x->eval_at(numerator_level,x).vector,poles)
                append!(samples,singularities)
                sort!(unique!(samples))
                values = [x in singularities ? ntuple(_->NaN, mode === :oot_ratio ? 2 : 1) : response(x)
                          for x in samples]
            else
                values = response.(samples)
            end
            legend = mode === :components ? "Blue αₛ   Red αᵥ   Green αₜ" :
                mode === :ratio ? "Blue signed αₜ/αᵥ" :
                mode === :oot ? "Blue |αᵥ,e|   Red |αᵥ,g|   Green |Δαₛ|" :
                "Blue |αₜ,e/αᵥ,e|   Red |αₜ,e/αᵥ,e|/sin θᵦ (approximate geometry diagnostic)"
            for i in 1:3
                curves[i][] = i <= length(first(values)) ?
                    [Point2d(x,v[i]) for (x,v) in zip(samples,values)] : Point2d[]
                roots = mode === :components ? zero_crossings(samples,x->response(x)[i],poles) : Float64[]
                zeros_by_curve[i][] = [Point2d(x,0) for x in roots]
            end
            if oot
                hits = map(samples) do x
                    g,e = eval_at(ground,x),eval_at(excited,x)
                    abs(e.vector)>=min_v && abs(ratio(e.tensor,e.vector))<=max_t &&
                        abs(g.vector)<=max_g && abs(e.scalar-g.scalar)<=max_ds
                end
                candidates[] = [Point2d(samples[i],0) for i in eachindex(samples) if hits[i]]
                ranges = String[]
                for i in eachindex(hits)
                    hits[i] && (i==1 || !hits[i-1]) || continue
                    stop = something(findnext(!,hits,i), length(hits)+1)-1
                    push!(ranges,@sprintf("%.6g–%.6g",samples[i],samples[stop]))
                end
                legend *= isempty(ranges) ? "   ·   No samples meet OOT filter" :
                    "   ·   Candidates (nm): " * join(first(ranges,min(4,length(ranges))),", ")
            else
                candidates[] = Point2d[]
            end
            resonances[] = filter(x->lo<=x<=hi,poles)
            isempty(resonances[]) && (resonances[] = [0.0])
            probe_line[] = [wavelength]
            autolimits!(axis)
            xlims!(axis,lo,hi)
            status.text[] = legend
            laser = 2π*C0*1e9/wavelength
            lines_at_probe = [t.label => (iszero(t.tensor) ? 0.0 : t.tensor*even_response(t.omega,laser,cutoff)/AU_POLARIZABILITY)
                              for t in model.terms]
            sort!(lines_at_probe;by=p->abs(last(p)),rev=true)
            contributions.text[] = "Tensor contributions at probe (a.u.)
" *
                join([@sprintf("%s   %+.6g",k,v) for (k,v) in lines_at_probe],"
")
            format_probe(name,x) = @sprintf("%s  %+.6g a.u.  (%+.6e SI)",name,x/AU_POLARIZABILITY,x)
            rows = [format_probe("αₛ",value.scalar),format_probe("αᵥ",value.vector),
                    format_probe("αₜ",value.tensor),@sprintf("αₜ/αᵥ  %+.6g",ratio(value.tensor,value.vector))]
            for m in -model.F:model.F
                vector_factor = iszero(model.F) ? 0.0 : helicity*m/(2model.F)
                a = value.scalar + value.vector*vector_factor +
                    value.tensor*tensor_factor(model.F,m)*(3pi_fraction-1)/2
                push!(rows,@sprintf("mF=%+.1f  Stark shift %+.6g Hz",m,-intensity*a/(2C0*EPS0*HPLANCK)))
            end
            roots = zero_crossings(samples,x->eval_at(model,x).tensor,poles)
            push!(rows,isempty(roots) ? "No isolated tensor zeros in range" :
                  "Tensor zeros (nm): "*join(round.(roots;sigdigits=7),", "))
            eg = eval_at(excited,wavelength)
            push!(rows,@sprintf("OOT |αₜ,e|/(|αᵥ,e| sin θᵦ)  %.6g",abs(ratio(eg.tensor,eg.vector))/sin(theta)))
            sublevels.text[] = join(rows,"
")
        catch err
            status.text[] = sprint(showerror,err)
        end
    end
    for trigger in (apply.clicks,level.selection,view.selection,units.selection)
        on(_->refresh(),trigger)
    end
    refresh()
    return (; figure,level,bounds,probe,exclusion,apply,status,view,units,angle,stark,criteria,curves,sublevels)
end

end

if abspath(PROGRAM_FILE) == @__FILE__
    import GLMakie
    GLMakie.activate!()
    viewer = PolarizabilityExplorer.plot_explorer()
    screen = display(GLMakie.Screen(; title="¹⁷¹Yb Vector Polarizability"), viewer.figure)
    wait(screen)
end
