# julia -t auto OOTFigures.jl force [output.png]
# julia -t auto OOTFigures.jl trajectory [output.png]
# julia OOTFigures.jl transverse [output-directory]
# julia OOTFigures.jl polarizability [output-directory]
# julia OOTFigures.jl clock-polarizability [output.png]
# julia OOTFigures.jl polarizability-6s5d [output.png]
if !isdefined(@__MODULE__, :OOT2DVisualizer)
    include(joinpath(@__DIR__, "OOT2DVisualizer.jl"))
end

module OOTFigures

using CairoMakie
using LinearAlgebra: dot, norm
using Random: RandomDevice, Xoshiro
using Printf: @printf, @sprintf
import ..OOT2DVisualizer as Viewer
import ..OOT

export grating_force_figure, trajectory_run, transverse_figures

const Physics = OOT.OOTPhysics
const Polarizability = OOT.PolarizabilityExplorer

function save_figure(path,fig)
    if lowercase(splitext(path)[2]) == ".png"
        save(path,fig;backend=CairoMakie,px_per_unit=4)
    else
        save(path,fig;backend=CairoMakie)
    end
end

function figure_config(p; kwargs...)
    cooling_waist = 1e-3*p.cooling_waist_mm
    initialize = OOT.initialize_oot
    return initialize(; geometry=:transverse, tensor_enabled=true, optical_pumping=true,
        stimulated_emission=true, auxiliary_wavelength=1e-9*p.wavelength_nm,
        auxiliary_waist=1e-6*p.aux_waist_um, auxiliary_power=6e-3*p.aux_power_mW,
        auxiliary_half_angle=1e-3*p.half_angle_mrad, beam_waist=cooling_waist,
        beam_intensity=2e-6*p.cooling_power_uW/(π*cooling_waist^2),
        detuning=1e3*p.detuning_kHz, kwargs...)
end

"""
    grating_force_figure(; levels=97, show_sites=true, config=Viewer.dressed_baseline(),
                           heading=nothing, display_plane=:grating)

Render the tensor-on scattering force at rest and the bluest coupled cooling
line using the 2D viewer's grating plane or its Cartesian xz slice.
"""
function grating_force_figure(; levels=97, show_sites=true, config=Viewer.dressed_baseline(),
                               heading=nothing, display_plane=:grating)
    levels >= 2 || throw(ArgumentError("levels must be at least 2"))
    display_plane in (:grating,:cartesian) || throw(ArgumentError("invalid display plane"))
    sites = Viewer.dressed_sites(config, true)
    plane = Viewer.site_display_plane(sites, Viewer.central_noise_widths(config.pairs), display_plane)
    panel = Viewer.dressed_plane_panel(config, true, sites, plane, levels)

    fig = Figure(size=(1250, 560))
    u_label, v_label = map(s -> replace(s, " · " => "\n"), plane.labels)
    force_axis = Axis(fig[1, 1]; title="Scattering force",
                      xlabel=u_label, ylabel=v_label, aspect=DataAspect())
    detuning_axis = Axis(fig[1, 3]; title="Bluest coupled line",
                         xlabel=u_label, ylabel=v_label, aspect=DataAspect())
    peak = max(eps()*1e-24, maximum(norm, panel.forces))
    force_plot = heatmap!(force_axis, panel.u, panel.v, norm.(panel.forces).*1e24;
                          colorrange=(0., 1e24peak))
    Colorbar(fig[1, 2], force_plot; label="Projected force (10⁻²⁴ N)")

    ids = 1:max(1, levels÷12):levels
    origins = [Point2f(panel.u[i], panel.v[j]) for i in ids for j in ids]
    scale = 0.08e6*minimum(plane.bounds)/peak
    directions = [Vec2f((scale.*panel.forces[i,j])...) for i in ids for j in ids]
    arrows2d!(force_axis, origins, directions; color=:white)

    detuning = map(response -> last(response.detuning)/1e3, panel.panel)
    detuning_plot = heatmap!(detuning_axis, panel.u, panel.v, detuning)
    Colorbar(fig[1, 4], detuning_plot; label="Detuning (kHz)")

    if show_sites
        to_point(q) = Point2f((1e6.*q)...)
        stable = Point2f[to_point(q) for q in panel.stable]
        projected = Point2f[to_point(z.q) for z in panel.zeros_found if abs(z.normal_force)>=1e-32]
        other = Point2f[to_point(z.q) for z in panel.zeros_found if abs(z.normal_force)<1e-32]
        scatter!(force_axis, stable; color=:orange, marker=:diamond)
        scatter!(force_axis, projected; color=:transparent, strokecolor=:cyan, strokewidth=2, marker=:circle)
        scatter!(force_axis, other; color=:white, marker=:xcross)
        Legend(fig[2, 1:4],
               [MarkerElement(marker=:diamond, color=:orange),
                MarkerElement(marker=:circle, color=:transparent, strokecolor=:cyan, strokewidth=2),
                MarkerElement(marker=:xcross, color=:white)],
               ["Stable 3D equilibrium", "Projected zero with normal force", "Other 3D force zero"];
               orientation=:horizontal, backgroundcolor=:gray25, labelcolor=:white)
    end

    isnothing(heading) || Label(fig[0, 1:4], heading; font=:bold)
    return fig
end

function field_geometry_figure(config=OOT.initialize_oot(;geometry=:transverse); levels=321)
    fig = Figure(size=(1040,535))
    geometry = Axis3(fig[1,1]; xlabel="x", ylabel="y", zlabel="z", aspect=(1,1,1),
                     title="Cooling axes and auxiliary beams")
    for axis in Physics.COOLING_AXES_3D
        lines!(geometry,[Point3f((-1 .* axis)...),Point3f(axis...)];color=:gray55,linestyle=:dash)
    end
    for (pair,color) in zip(config.trap.pairs,(:firebrick,:royalblue,:forestgreen))
        for direction in Physics.beam_geometry(pair).directions
            lines!(geometry,[Point3f(0,0,0),Point3f(direction...)];color,linewidth=3)
        end
    end
    Label(fig[2,1],"Dashed: cooling beams   ·   Solid: auxiliary beams";fontsize=14)

    extent = 2e6*OOT.well_half_width(config)
    xs = range(-extent,extent;length=levels)
    field = [OOT.trap_observables((1e-6x,0.,1e-6z),config.trap).excited for x in xs,z in xs]
    magnitude = map(s->norm(s.field)*1e6,field)
    panel = GridLayout(fig[1,2])
    ax = Axis(panel[1,1];title="Fictitious field magnitude",xlabel="x (µm)",ylabel="z (µm)",aspect=DataAspect())
    heat = heatmap!(ax,xs,xs,magnitude)
    Colorbar(panel[1,2],heat;label="µT")
    Label(fig[2,2],"Excited ³P₁ manifold  ·  y = 0  ·  Cartesian cooling coordinates";fontsize=14)
    return fig
end

function transverse_stark_figure(; waist=100e-6, levels=481)
    power = OOT.TRANSVERSE_POWER*(waist/OOT.TRANSVERSE_WAIST)^2
    config = OOT.initialize_oot(;geometry=:transverse,auxiliary_waist=waist,auxiliary_power=power)
    u = Physics.to_cooling_frame((1.,0.,0.))
    v = Physics.to_cooling_frame((0.,1/sqrt(2),1/sqrt(2)))
    xs = range(-110.,110.;length=levels)
    field = [OOT.trap_observables(1e-6 .* (x .* u .+ y .* v),config.trap).excited.field for x in xs,y in xs]
    level = config.trap.excited
    scale = level.gF*Physics.MU_B*level.F/(1e3*Physics.HPLANCK)
    maps = (scale.*norm.(field),scale.*map(b->dot(b,u),field),scale.*map(b->dot(b,v),field))
    fig = Figure(size=(1450,510))
    for (j,title) in enumerate(("Local-field stretched branch","Quantization axis +u","Quantization axis +v"))
        panel = GridLayout(fig[1,j])
        ax = Axis(panel[1,1];title,xlabel="u · grating 1 (µm)",
                  ylabel="v · (gratings 2 + 3)/√2 (µm)",aspect=DataAspect())
        peak = maximum(abs,maps[j])
        heat = heatmap!(ax,xs,xs,maps[j];colormap=j==1 ? :viridis : :balance,
                       colorrange=(j==1 ? 0. : -peak,peak))
        Colorbar(panel[1,2],heat;label="ΔEᵛ/h (kHz)")
    end
    Label(fig[2,1:3],"³P₁ · F = 3/2, mF = +3/2   |   $(round(Int,1e6waist)) µm auxiliary waist   |   10 mrad half-angle")
    return fig
end

function single_atom_trapping_figure(; seed=5318)
    config = OOT.initialize_oot(;geometry=:transverse,atom_count=1,total_steps=2500,record_interval=2)
    result = OOT.simulate(config;rng=Xoshiro(seed))
    position = only(result.trajectories)
    velocity = only(result.momentum_history)
    times_ms = 1e3 .* only(result.times)
    timerange = (0.,last(times_ms))
    points = [Point3f((1e6 .* p)...) for p in position]
    fig = Figure(size=(1230,550))
    ax = Axis3(fig[1,1];title="Single trapped atom",xlabel="x (µm)",ylabel="y (µm)",
               zlabel="z (µm)",aspect=:data)
    phase = Axis(fig[1,2];title="Phase space",xlabel="z (µm)",ylabel="v𝓏 (mm/s)")
    style = (;color=times_ms,colorrange=timerange,colormap=:viridis,linewidth=1.6)
    path = lines!(ax,points;style...)
    lines!(phase,[p[3] for p in points],[1e3*p[3]/config.mass for p in velocity];style...)
    scatter!(ax,[Point3f(0,0,0)];color=:crimson,marker=:xcross,markersize=13)
    scatter!(phase,[0.],[0.];color=:crimson,marker=:xcross,markersize=13,label="Trap center")
    axislegend(phase;position=:rt)
    Colorbar(fig[1,3],path;label="Time (ms)")
    return (;fig,result)
end

function transverse_figures(folder=joinpath(@__DIR__,"figures"))
    mkpath(folder)
    trapping = single_atom_trapping_figure()
    only(trapping.result.sustained_containment) || error("The illustration seed left the central well")
    waist = 100e-6
    power = OOT.TRANSVERSE_POWER*(waist/OOT.TRANSVERSE_WAIST)^2
    narrow = OOT.initialize_oot(;geometry=:transverse,auxiliary_waist=waist,auxiliary_power=power)
    narrow_model = Viewer.dressed_baseline(narrow)
    files = ("transverse_cartesian_field_geometry.png" => field_geometry_figure(),
             "transverse_cartesian_grating_force.png" => grating_force_figure(),
             "transverse_cartesian_grating_force_100um.png" => grating_force_figure(;config=narrow_model),
             "transverse_scattering_force_xz_100um.png" => grating_force_figure(;config=narrow_model,
                 display_plane=:cartesian,heading="Cartesian xz plane · y = 0"),
             "transverse_vector_stark_shift_grating_plane_100um.png" => transverse_stark_figure(),
             "transverse_cartesian_confinement.png" => trapping.fig)
    for (name,fig) in files
        path = joinpath(folder,name)
        save_figure(path,fig)
        println(abspath(path))
    end
end

function polarizability_figures(folder=joinpath(@__DIR__,"figures"))
    ground = OOT.GROUND_POLARIZABILITY_MODEL
    excited = OOT.COOLING_VECTOR_TENSOR_MODEL
    au = Polarizability.AU_POLARIZABILITY
    cutoff = Polarizability.DEFAULT_EXCLUSION_HZ
    broad = Figure(size=(1050,550))
    ax = Axis(broad[1,1]; title="Vector polarizability of ¹⁷¹Yb", xlabel="Vacuum wavelength (nm)",
              ylabel="Vector polarizability (a.u.)", yscale=Makie.Symlog10(0.1))
    hlines!(ax,[0.];color=:gray70,linewidth=1)
    for (model,label,color) in ((ground,"¹S₀ · F = 1/2",:royalblue),
                                (excited,"³P₁ · F = 3/2",:firebrick))
        xs = Polarizability.wavelength_grid(350.,2000.,model.terms,cutoff)
        values = [Polarizability.vector_polarizability(model.vector,x)/au for x in xs]
        lines!(ax,xs,values;label,color,linewidth=2)
    end
    xlims!(ax,350.,2000.)
    axislegend(ax;position=:rt)
    Label(broad[2,1],"Signed logarithmic scale outside ±0.1 a.u.  ·  100 MHz excluded on either side of resonances";fontsize=14)

    zoom = Figure(size=(1050,550))
    ax = Axis(zoom[1,1];title="³P₁ (F = 3/2) polarizabilities near ³D₂",
              xlabel="Vacuum wavelength (nm)",ylabel="Polarizability (a.u.)",
              yscale=Makie.Symlog10(1e3),xtickformat=values->string.(round.(values;digits=3)))
    lo,hi = 1479.,1480.
    xs = Polarizability.wavelength_grid(lo,hi,excited.terms,cutoff)
    response = Polarizability.polarizabilities.(Ref(excited),xs)
    hlines!(ax,[0.];color=:gray70,linewidth=1)
    for (component,color) in ((:scalar,:royalblue),(:vector,:firebrick),(:tensor,:forestgreen))
        values = [getproperty(value,component)/au for value in response]
        lines!(ax,xs,values;label=uppercasefirst(string(component)),color,linewidth=2)
    end
    line = only(l for l in OOT.YB171.lines if l.from_manifold==3 && l.to_manifold==7)
    poles = [2π*Physics.C0*1e9/abs(t.omega) for t in excited.terms if t.line_id==line.id]
    vlines!(ax,poles;color=:gray50,linestyle=:dash,linewidth=1,label="³D₂ hyperfine resonances")
    chosen_nm = round(1e9*OOT.TRANSVERSE_WAVELENGTH;digits=4)
    vlines!(ax,[chosen_nm];color=:black,linestyle=:dot,linewidth=2,label="Operating wavelength ($chosen_nm nm)")
    xlims!(ax,lo,hi)
    Legend(zoom[1,2],ax;framevisible=false)
    Label(zoom[2,1],"Signed logarithmic scale outside ±1,000 a.u.  ·  100 MHz excluded on either side of resonances";fontsize=14)

    mkpath(folder)
    for (name,fig) in (("yb171_vector_polarizability_broad.png",broad),
                       ("yb171_3p1_polarizability_near_3d2.png",zoom))
        path = joinpath(folder,name)
        save_figure(path,fig)
        println(abspath(path))
    end
end

"""Auxiliary scattering rate per unit intensity (s⁻¹ per W m⁻²) out of ³P₁ (F = 3/2),
averaged over Zeeman sublevels and polarization, through the (6s5d) ³D₁ and ³D₂ levels."""
function auxiliary_rate_per_intensity(model,wavelength_nm;weight=band->1.0)
    omega = 2π*Physics.C0*1e9/wavelength_nm
    prefactor = 2/(Physics.C0*Physics.EPS0*Physics.HBAR^2)
    return sum(model.bands) do band
        strength = sum(D->sum(abs2,D),band.dipoles)/12
        weight(band)*prefactor*band.linewidth/(band.linewidth^2+4*(omega-band.omega)^2)*strength
    end
end

"""Auxiliary power and scattering needed for the default trap stiffness near (6s5d) ³D₁ and ³D₂.

Stiffness is taken proportional to (|α_v + α_T|)·I. The required power is scaled
from the 51.5 mW default at 1479.734 nm, and the per-atom scattering rate from its
trap-centre steady state, assuming the same ³P₁ occupation (same δ_eff).
"""
function polarizability_merit_figure(path=joinpath(@__DIR__,"figures","yb171_3p1_constant_stiffness_scattering.png");
                                     span_nm=1.0)
    excited = OOT.COOLING_VECTOR_TENSOR_MODEL
    model = OOT.auxiliary_loss_model()
    cutoff = Polarizability.DEFAULT_EXCLUSION_HZ
    effective(x) = let a = Polarizability.polarizabilities(excited,x)
        abs(a.vector+a.tensor)
    end
    reference_nm = 1e9*OOT.TRANSVERSE_WAVELENGTH
    reference = OOT.initialize_oot(;geometry=:transverse,atom_count=1,auxiliary_photon_scattering=true)
    origin = (0.,0.,0.)
    excited_density = OOT.dressed_stationary(reference,origin,origin).densities[2]
    reference_rate = real(sum(excited_density .* transpose(OOT.auxiliary_scattering_operator(
        reference.auxiliary_loss,OOT.auxiliary_sources(reference.trap),origin))))
    power(x) = (e = effective(x); e > 0 ? 1e3*OOT.TRANSVERSE_POWER*effective(reference_nm)/e : NaN)
    rate(x) = (e = effective(x); e > 0 ? reference_rate*effective(reference_nm)/e*
        auxiliary_rate_per_intensity(model,x)/auxiliary_rate_per_intensity(model,reference_nm) : NaN)
    vector_rate(x) = reference_rate*abs(Polarizability.polarizabilities(excited,reference_nm).vector)/
        abs(Polarizability.polarizabilities(excited,x).vector)*
        auxiliary_rate_per_intensity(model,x)/auxiliary_rate_per_intensity(model,reference_nm)
    markers = [(reference_nm,"1479.734 nm (default)",:black),(1538.976907,"1538.977 nm",:darkorange),
               (1539.144484,"1539.144 nm (αT = 0)",:purple),(1539.357567,"1539.358 nm (³D₁ red)",:teal)]
    fig = Figure(size=(1500,900))
    Label(fig[0,1:2],"³P₁ (F = 3/2) auxiliary light at the default trap stiffness, (|αv + αT|)·I fixed";fontsize=20,font=:bold)
    power_axes,rate_axes = Axis[],Axis[]
    for (column,(manifold,name)) in enumerate(((6,"³D₁"),(7,"³D₂")))
        line = only(l for l in OOT.YB171.lines if l.from_manifold==3 && l.to_manifold==manifold)
        poles = [2π*Physics.C0*1e9/abs(t.omega) for t in excited.terms if t.line_id==line.id]
        center = sum(poles)/length(poles)
        lo,hi = center-span_nm/2,center+span_nm/2
        top = Axis(fig[1,column];title="Near ³P₁ → (6s5d) $name",ylabel=column==1 ? "Auxiliary power (mW)" : "",
                   yscale=log10,xticklabelsvisible=false)
        bottom = Axis(fig[2,column];xlabel="Vacuum wavelength (nm)",
                      ylabel=column==1 ? "Auxiliary scattering per atom (s⁻¹)" : "",
                      yscale=log10,xtickformat=values->string.(round.(values;digits=2)))
        xs = Polarizability.wavelength_grid(lo,hi,excited.terms,cutoff)
        lines!(top,xs,power.(xs);color=:royalblue,linewidth=2.4)
        lines!(bottom,xs,vector_rate.(xs);color=:gray55,linestyle=:dash,linewidth=1.5)
        lines!(bottom,xs,rate.(xs);color=:firebrick,linewidth=2.4)
        for ax in (top,bottom)
            vlines!(ax,poles;color=:gray50,linestyle=:dot,linewidth=1)
            xlims!(ax,lo,hi)
        end
        for (x,label,color) in markers
            lo <= x <= hi || continue
            scatter!(top,[x],[power(x)];color,markersize=13)
            scatter!(bottom,[x],[rate(x)];color,markersize=13)
            @printf("%-24s power %8.3f mW | aux scattering %8.3f s⁻¹ (vector only %8.3f)\n",label,power(x),rate(x),vector_rate(x))
        end
        push!(power_axes,top); push!(rate_axes,bottom)
    end
    linkyaxes!(power_axes...); linkyaxes!(rate_axes...)
    linkxaxes!(power_axes[1],rate_axes[1]); linkxaxes!(power_axes[2],rate_axes[2])
    Legend(fig[1:2,3],[LineElement(color=:royalblue,linewidth=2.4),LineElement(color=:firebrick,linewidth=2.4),
                       LineElement(color=:gray55,linestyle=:dash,linewidth=1.5),
                       [MarkerElement(marker=:circle,color=c,markersize=13) for (_,_,c) in markers]...],
           ["Required power","Scattering, |αv + αT|","Scattering, |αv| only",[l for (_,l,_) in markers]...];framevisible=false)
    Label(fig[3,1:2],@sprintf("Scaled from the default: 51.5 mW and %.2f s⁻¹ at 1479.734 nm (δ_eff ≈ −200 kHz)  ·  scattering via (6s5d) ³D₁ and ³D₂ only, sublevel- and polarization-averaged  ·  ",reference_rate);fontsize=13)
    mkpath(dirname(path))
    save_figure(path,fig)
    println(abspath(path))
    return fig
end

"""Stiffness per auxiliary scattering, |α_v + α_T|/(R/I), relative to 1479.734 nm."""
function polarizability_ratio_figure(path=joinpath(@__DIR__,"figures","yb171_3p1_stiffness_per_scattering_ratio.png");
                                     span_nm=1.0)
    excited = OOT.COOLING_VECTOR_TENSOR_MODEL
    model = OOT.auxiliary_loss_model()
    cutoff = Polarizability.DEFAULT_EXCLUSION_HZ
    reference_nm = 1e9*OOT.TRANSVERSE_WAVELENGTH
    raw(x,tensor) = let a = Polarizability.polarizabilities(excited,x)
        abs(a.vector+tensor*a.tensor)/auxiliary_rate_per_intensity(model,x)
    end
    ratio(x) = (r = raw(x,true)/raw(reference_nm,true); r > 0 ? r : NaN)
    vector_ratio(x) = raw(x,false)/raw(reference_nm,false)
    markers = [(reference_nm,"1479.734 nm (default)",:black),(1538.976907,"1538.977 nm",:darkorange),
               (1539.144484,"1539.144 nm (αT = 0)",:purple),(1539.357567,"1539.358 nm (³D₁ red)",:teal)]
    fig = Figure(size=(1500,620))
    Label(fig[0,1:2],"³P₁ (F = 3/2): trap stiffness per auxiliary scattering, |αv + αT| / (R/I), relative to 1479.734 nm";
          fontsize=20,font=:bold)
    axes = Axis[]
    for (column,(manifold,name)) in enumerate(((6,"³D₁"),(7,"³D₂")))
        line = only(l for l in OOT.YB171.lines if l.from_manifold==3 && l.to_manifold==manifold)
        poles = [2π*Physics.C0*1e9/abs(t.omega) for t in excited.terms if t.line_id==line.id]
        center = sum(poles)/length(poles)
        lo,hi = center-span_nm/2,center+span_nm/2
        ax = Axis(fig[1,column];title="Near ³P₁ → (6s5d) $name",xlabel="Vacuum wavelength (nm)",
                  ylabel=column==1 ? "Ratio relative to default" : "",yscale=log10,yticks=([1e-3,1e-2,0.1,0.2,0.5,1,2],["0.001","0.01","0.1","0.2","0.5","1","2"]),
                  xtickformat=values->string.(round.(values;digits=2)))
        xs = Polarizability.wavelength_grid(lo,hi,excited.terms,cutoff)
        hlines!(ax,[1.];color=:black,linestyle=:dot,linewidth=1)
        lines!(ax,xs,vector_ratio.(xs);color=:gray55,linestyle=:dash,linewidth=1.5)
        lines!(ax,xs,ratio.(xs);color=:firebrick,linewidth=2.4)
        vlines!(ax,poles;color=:gray50,linestyle=:dot,linewidth=1)
        for (x,label,color) in markers
            lo <= x <= hi || continue
            scatter!(ax,[x],[ratio(x)];color,markersize=13)
            @printf("%-24s ratio %.4f (|αv| only %.4f)\n",label,ratio(x),vector_ratio(x))
        end
        xlims!(ax,lo,hi)
        ylims!(ax,1e-3,2.5)
        push!(axes,ax)
    end
    linkyaxes!(axes...)
    Legend(fig[1,3],[LineElement(color=:firebrick,linewidth=2.4),LineElement(color=:gray55,linestyle=:dash,linewidth=1.5),
                     [MarkerElement(marker=:circle,color=c,markersize=13) for (_,_,c) in markers]...],
           ["|αv + αT|","|αv| only",[l for (_,l,_) in markers]...];framevisible=false)
    Label(fig[2,1:2],"R/I: auxiliary scattering per unit intensity via (6s5d) ³D₁ and ³D₂, averaged over ³P₁ sublevels and polarization  ·  1 = default (dotted)";fontsize=13)
    mkpath(dirname(path))
    save_figure(path,fig)
    println(abspath(path))
    return fig
end

"""Stiffness per metastable loss, |α_v + α_T|/(R_dark/I), relative to 1479.734 nm.

R_dark counts auxiliary scattering that ends in ³P₀ or ³P₂, using each (6s5d)³D_J
intermediate's decay branching. The dashed curve divides by all scattering instead.
"""
function polarizability_loss_ratio_figure(path=joinpath(@__DIR__,"figures","yb171_3p1_stiffness_per_metastable_loss.png");
                                          span_nm=1.0)
    excited = OOT.COOLING_VECTOR_TENSOR_MODEL
    model = OOT.auxiliary_loss_model()
    cutoff = Polarizability.DEFAULT_EXCLUSION_HZ
    reference_nm = 1e9*OOT.TRANSVERSE_WAVELENGTH
    effective(x) = let a = Polarizability.polarizabilities(excited,x)
        abs(a.vector+a.tensor)
    end
    dark(x) = auxiliary_rate_per_intensity(model,x;weight=OOT.dark_branching)
    total(x) = auxiliary_rate_per_intensity(model,x)
    normalized(f) = x -> (r = (effective(x)/f(x))/(effective(reference_nm)/f(reference_nm)); r > 0 ? r : NaN)
    loss_ratio,scatter_ratio = normalized(dark),normalized(total)
    markers = [(reference_nm,"1479.734 nm (default)",:black),(1538.976907,"1538.977 nm",:darkorange),
               (1539.144484,"1539.144 nm (αT = 0)",:purple),(1539.357567,"1539.358 nm (³D₁ red)",:teal)]
    ticks = [1e-4,1e-3,1e-2,0.1,0.2,0.5,1,2]
    fig = Figure(size=(1500,620))
    Label(fig[0,1:2],"³P₁ (F = 3/2): trap stiffness per loss to ³P₀ + ³P₂, |αv + αT| / (R_dark/I), relative to 1479.734 nm";
          fontsize=20,font=:bold)
    axes = Axis[]
    for (column,(manifold,name)) in enumerate(((6,"³D₁"),(7,"³D₂")))
        line = only(l for l in OOT.YB171.lines if l.from_manifold==3 && l.to_manifold==manifold)
        poles = [2π*Physics.C0*1e9/abs(t.omega) for t in excited.terms if t.line_id==line.id]
        center = sum(poles)/length(poles)
        lo,hi = center-span_nm/2,center+span_nm/2
        ax = Axis(fig[1,column];title="Near ³P₁ → (6s5d) $name",xlabel="Vacuum wavelength (nm)",
                  ylabel=column==1 ? "Ratio relative to default" : "",yscale=log10,
                  yticks=(ticks,["10⁻⁴","0.001","0.01","0.1","0.2","0.5","1","2"]),
                  xtickformat=values->string.(round.(values;digits=2)))
        xs = Polarizability.wavelength_grid(lo,hi,excited.terms,cutoff)
        hlines!(ax,[1.];color=:black,linestyle=:dot,linewidth=1)
        lines!(ax,xs,scatter_ratio.(xs);color=:gray55,linestyle=:dash,linewidth=1.5)
        lines!(ax,xs,loss_ratio.(xs);color=:firebrick,linewidth=2.4)
        vlines!(ax,poles;color=:gray50,linestyle=:dot,linewidth=1)
        for (x,label,color) in markers
            lo <= x <= hi || continue
            scatter!(ax,[x],[loss_ratio(x)];color,markersize=13)
            @printf("%-24s per loss %.4f | per scattering %.4f | dark fraction %.3f\n",
                    label,loss_ratio(x),scatter_ratio(x),dark(x)/total(x))
        end
        xlims!(ax,lo,hi)
        ylims!(ax,1e-4,2.5)
        push!(axes,ax)
    end
    linkyaxes!(axes...)
    Legend(fig[1,3],[LineElement(color=:firebrick,linewidth=2.4),LineElement(color=:gray55,linestyle=:dash,linewidth=1.5),
                     [MarkerElement(marker=:circle,color=c,markersize=13) for (_,_,c) in markers]...],
           ["Per loss to ³P₀ + ³P₂","Per scattered photon",[l for (_,l,_) in markers]...];framevisible=false)
    Label(fig[2,1:2],"Branching to ³P₀/³P₂: 63.8 %/1.0 % via ³D₁, 0 %/12.2 % via ³D₂  ·  rates averaged over ³P₁ sublevels and polarization  ·  1 = default (dotted)";fontsize=13)
    mkpath(dirname(path))
    save_figure(path,fig)
    println(abspath(path))
    return fig
end

"""Side-by-side ³P₁ (F = 3/2) polarizabilities near the (6s5d) ³D₁ and ³D₂ lines."""
function polarizability_6s5d_figure(path=joinpath(@__DIR__,"figures","yb171_3p1_polarizability_6s5d_3d1_3d2.png");
                                    span_nm=1.0)
    excited = OOT.COOLING_VECTOR_TENSOR_MODEL
    au = Polarizability.AU_POLARIZABILITY
    cutoff = Polarizability.DEFAULT_EXCLUSION_HZ
    fig = Figure(size=(1500,600))
    Label(fig[0,1:2],"³P₁ (F = 3/2) polarizabilities of ¹⁷¹Yb near the (6s5d) ³D₁ and ³D₂ lines";
          fontsize=20,font=:bold)
    chosen_nm = round(1e9*OOT.TRANSVERSE_WAVELENGTH;digits=4)
    axes = Axis[]
    for (column,(manifold,name)) in enumerate(((6,"³D₁"),(7,"³D₂")))
        line = only(l for l in OOT.YB171.lines if l.from_manifold==3 && l.to_manifold==manifold)
        resonant = [t for t in excited.terms if t.line_id==line.id]
        poles = [2π*Physics.C0*1e9/abs(t.omega) for t in resonant]
        center = sum(poles)/length(poles)
        lo,hi = center-span_nm/2,center+span_nm/2
        ax = Axis(fig[1,column];title="³P₁ → (6s5d) $name  ($(round(center;digits=2)) nm)",
                  xlabel="Vacuum wavelength (nm)",ylabel=column==1 ? "Polarizability (a.u.)" : "",
                  yscale=Makie.Symlog10(1e3),xtickformat=values->string.(round.(values;digits=2)))
        xs = Polarizability.wavelength_grid(lo,hi,excited.terms,cutoff)
        response = Polarizability.polarizabilities.(Ref(excited),xs)
        hlines!(ax,[0.];color=:gray70,linewidth=1)
        for (component,color) in ((:scalar,:royalblue),(:vector,:firebrick),(:tensor,:forestgreen))
            values = [getproperty(value,component)/au for value in response]
            lines!(ax,xs,values;label=uppercasefirst(string(component)),color,linewidth=2)
        end
        vlines!(ax,poles;color=:gray50,linestyle=:dash,linewidth=1,label="Hyperfine resonances")
        for (t,x) in zip(resonant,poles)
            left = x == minimum(poles)
            label = "F′=$(numerator(t.Fp))/$(denominator(t.Fp))"
            text!(ax,x,1.5e8;text=left ? label*" " : " "*label,fontsize=12,color=:gray35,
                  align=(left ? :right : :left,:center))
        end
        if lo <= chosen_nm <= hi
            vlines!(ax,[chosen_nm];color=:black,linestyle=:dot,linewidth=2,label="Operating wavelength ($chosen_nm nm)")
        end
        xlims!(ax,lo,hi)
        push!(axes,ax)
    end
    linkyaxes!(axes...)
    Legend(fig[1,3],axes[2];framevisible=false)
    Label(fig[2,1:2],"Signed logarithmic scale outside ±1,000 a.u.  ·  100 MHz excluded on either side of resonances";fontsize=14)
    mkpath(dirname(path))
    save_figure(path,fig)
    println(abspath(path))
    return fig
end

function clock_polarizability_figure(path=joinpath(@__DIR__,"figures","yb171_clock_total_polarizability.png"))
    lo, hi = 350., 2500.
    ticks = [350, 400, 500, 650, 800, 1000, 1400, 2000, 2500]
    fig = Figure(size=(1000,535))
    ax = Axis(fig[1,1];title="Total dynamic polarizability of ¹⁷¹Yb",
              xlabel="Vacuum wavelength (nm)",ylabel="Polarizability (a.u.)",
              xscale=log10,xticks=(ticks,string.(ticks)))
    hlines!(ax,[0.];color=:gray65,linewidth=1)
    resonances = Tuple{Float64,Symbol}[]
    for (id,label,color) in ((2,"³P₀",:goldenrod),(1,"¹S₀",:royalblue))
        model = Polarizability.polarizability_model(id,1;atom=OOT.YB171)
        xs = Polarizability.wavelength_grid(lo,hi,model.terms,Polarizability.DEFAULT_EXCLUSION_HZ)
        values = [Polarizability.polarizabilities(model,x).scalar/Polarizability.AU_POLARIZABILITY for x in xs]
        for line_id in unique(t.line_id for t in model.terms)
            poles = [2π*Physics.C0*1e9/abs(t.omega) for t in model.terms if t.line_id==line_id]
            filter!(x -> lo <= x <= hi,poles)
            isempty(poles) && continue
            push!(resonances,(sum(poles)/length(poles),color))
        end
        lines!(ax,xs,values;label,color,linewidth=2.4)
    end
    for (x,color) in resonances
        # The hyperfine components are unresolved on this wavelength scale.
        vlines!(ax,[x];color=:white,linewidth=3)
        vlines!(ax,[x];color,linestyle=:dash,linewidth=1.5)
        text!(ax,x+0.013x,1130;text="$(round(Int,x)) nm",align=(:left,:center),color,fontsize=12)
    end
    limits!(ax,lo,hi,-1200,1200)
    axislegend(ax;position=:rb,framevisible=false)
    Label(fig[2,1],"Dashed lines mark resonances · Resonant excursions extend beyond the vertical range";fontsize=13)
    mkpath(dirname(path))
    save_figure(path,fig)
    println(abspath(path))
    return fig
end

"""Run a transverse trajectory figure using the units shown in the parameter window."""
function trajectory_run(p; repump=false, progress=nothing)
    isfinite(p.duration_ms) && p.duration_ms > 0 && isfinite(p.step_us) && p.step_us > 0 ||
        throw(ArgumentError("duration and timestep must be positive and finite"))
    isfinite(p.radius_um) && p.radius_um >= 0 ||
        throw(ArgumentError("starting radius must be finite and nonnegative"))
    isfinite(p.sample_us) && p.sample_us > 0 ||
        throw(ArgumentError("plot sampling interval must be positive and finite"))
    dt = 1e-6*p.step_us
    steps = max(1, round(Int, 1e-3*p.duration_ms/dt))
    interval = max(1, round(Int, 1e-6*p.sample_us/dt))
    config = figure_config(p; atom_count=p.atoms, initial_temperature=1e-6*p.temperature_uK,
        total_steps=steps, time_step=dt, record_interval=interval, gravity=-9.81,
        auxiliary_photon_scattering=true, metastable_repumping=repump)
    seed = rand(RandomDevice(), UInt64)
    println("Trajectory RNG seed ", seed)
    rng = Xoshiro(seed)
    starts = OOT.central_load_positions(rng, config.atom_count, 1e-6*p.radius_um)
    result = OOT.simulate(config; rng, initial_positions=starts, parallel=true, yield_interval=100,
                          progress, remove_shelved=!repump)
    fig = OOT.plot_trajectories_3d(result)
    elapsed_ms = round(1e3*result.duration; sigdigits=6)
    Label(fig[2, 1], "$elapsed_ms ms  ·  Seed $seed  ·  $(count(result.endpoint_containment))/$(p.atoms) in central well  ·  $(count(result.lost)) lost")
    return (; fig, result, seed)
end

function figure_parameters(mode)
    auxiliary_power = round(1e3*OOT.TRANSVERSE_POWER/6; sigdigits=3)
    cooling_waist = OOT.OOTPhysics.DEFAULT_COOLING_WAIST
    cooling_power = 1e6*OOT.OOTPhysics.DEFAULT_COOLING_SATURATION*
                    OOT.cooling_saturation_intensity*π*cooling_waist^2/2
    common = (
        wavelength_nm=("Auxiliary wavelength (nm)", round(1e9*OOT.TRANSVERSE_WAVELENGTH; digits=3)),
        half_angle_mrad=("Crossing half-angle (mrad)", 1e3*OOT.TRANSVERSE_HALF_ANGLE),
        cooling_power_uW=("Cooling power per beam (µW)", round(cooling_power; sigdigits=3)),
        cooling_waist_mm=("Cooling waist radius (mm)", 1e3*cooling_waist),
        detuning_kHz=("Bare cooling detuning (kHz)", 1e-3*OOT.TRANSVERSE_DETUNING),
    )
    if mode === :force
        return (; common..., waists=("Auxiliary waist radii (µm, comma-separated)", "100, 1600"),
            aux_waist_um=("Reference auxiliary waist (µm)", 1e6*OOT.TRANSVERSE_WAIST),
            aux_power_mW=("Auxiliary power per beam at reference waist (mW)", auxiliary_power),
            levels=("Grid points per axis", 97))
    end
    return (; common..., aux_waist_um=("Auxiliary waist radius (µm)", 1e6*OOT.TRANSVERSE_WAIST),
        aux_power_mW=("Auxiliary power per beam (mW)", auxiliary_power),
        atoms=("Number of atoms", 20), duration_ms=("Simulation time (ms)", 250.0),
        temperature_uK=("Starting temperature (µK)", 10.0), radius_um=("Starting sphere radius (µm)", 25.9),
        step_us=("Mechanical timestep (µs)", 10.0), sample_us=("Plot sampling interval (µs)", 100.0))
end

function parameter_window(gl, mode, output)
    parameters = figure_parameters(mode)
    trajectory = mode === :trajectory
    form = Figure(size=trajectory ? (980, 430) : (740, 470))
    actions = GridLayout(form[1, 1])
    run = Button(actions[1, 1]; label="Generate figure")
    status = Label(actions[1, 2], ""; tellwidth=false, halign=:left)
    inputs = GridLayout(form[2, 1])
    rows = trajectory ? cld(length(parameters), 2) : length(parameters)
    fields = map(enumerate(values(parameters)) |> collect) do (index, (label, value))
        row = mod1(index, rows)
        column = 2*((index-1) ÷ rows)+1
        Label(inputs[row, column], label; halign=:right)
        Textbox(inputs[row, column+1]; stored_string=string(value), width=trajectory ? 145 : 200)
    end
    repump_menu = if trajectory
        Label(inputs[rows, 3], "Metastable atoms"; halign=:right)
        Menu(inputs[rows, 4]; options=[("Remove on shelving", false), ("Repump", true)])
    else
        Label(form[3, 1], "Power scales with waist squared to preserve peak intensity.")
        nothing
    end
    running = Ref(false)
    screens = []
    function present(fig, path)
        mkpath(dirname(abspath(path)))
        save_figure(path,fig)
        push!(screens, display(gl.Screen(; title=basename(path)), fig))
        println(abspath(path))
    end
    on(run.clicks) do _
        running[] && return
        running[] = true
        status.text[] = "Generating…"
        @async try
            p = NamedTuple{keys(parameters)}(map(Tuple(fields), values(parameters)) do field, (_, value)
                text = strip(field.displayed_string[])
                value isa AbstractString ? text : parse(typeof(value), text)
            end)
            if mode === :trajectory
                run_result = trajectory_run(p; repump=repump_menu.selection[],
                    progress=(n,total)->(status.text[]="Simulating: $n / $total steps"))
                path = isnothing(output) ? joinpath(@__DIR__, "figures", "trajectory_$(run_result.seed).png") : output
                present(run_result.fig, path)
            else
                waists = parse.(Float64, split(p.waists, ','))
                all(w->isfinite(w) && w>0, (p.aux_waist_um,waists...)) ||
                    throw(ArgumentError("auxiliary waist radii must be positive and finite"))
                path = isnothing(output) ? joinpath(@__DIR__, "figures", "grating_force_tensor.png") : output
                stem, extension = splitext(path)
                for waist in unique(waists)
                    variant = merge(p, (; aux_waist_um=waist, aux_power_mW=p.aux_power_mW*(waist/p.aux_waist_um)^2))
                    config = Viewer.dressed_baseline(figure_config(variant))
                    label = isinteger(waist) ? string(Int(waist)) : string(waist)
                    fig = grating_force_figure(; config, p.levels, heading="Auxiliary waist $label µm")
                    present(fig, length(waists)==1 && !isnothing(output) ? path : "$(stem)_$(label)um$(extension)")
                end
            end
            status.text[] = "Saved figure output."
        catch err
            status.text[] = sprint(showerror, err)
            showerror(stderr, err, catch_backtrace())
            println(stderr)
        finally
            running[] = false
        end
    end
    screen = display(gl.Screen(; title=trajectory ? "OOT trajectory figure parameters" : "OOT force figure parameters",
                               scalefactor=1.0), form)
    wait(screen)
    while running[]
        sleep(0.1)
    end
    foreach(wait, screens)
end

end # module

if abspath(PROGRAM_FILE) == @__FILE__
    1 <= length(ARGS) <= 2 && first(ARGS) in ("force", "trajectory", "transverse", "polarizability", "polarizability-6s5d", "polarizability-merit", "polarizability-ratio", "polarizability-loss-ratio", "clock-polarizability") ||
        error("Usage: julia OOTFigures.jl {force|trajectory|clock-polarizability|polarizability-6s5d} [output.png], or OOTFigures.jl {transverse|polarizability} [output-directory]")
    if first(ARGS) == "transverse"
        OOTFigures.transverse_figures(ARGS[2:end]...)
    elseif first(ARGS) == "polarizability"
        OOTFigures.polarizability_figures(ARGS[2:end]...)
    elseif first(ARGS) == "polarizability-loss-ratio"
        OOTFigures.polarizability_loss_ratio_figure(ARGS[2:end]...)
    elseif first(ARGS) == "polarizability-ratio"
        OOTFigures.polarizability_ratio_figure(ARGS[2:end]...)
    elseif first(ARGS) == "polarizability-merit"
        OOTFigures.polarizability_merit_figure(ARGS[2:end]...)
    elseif first(ARGS) == "polarizability-6s5d"
        OOTFigures.polarizability_6s5d_figure(ARGS[2:end]...)
    elseif first(ARGS) == "clock-polarizability"
        OOTFigures.clock_polarizability_figure(ARGS[2:end]...)
    else
        import GLMakie
        GLMakie.activate!()
        OOTFigures.parameter_window(GLMakie, Symbol(first(ARGS)), get(ARGS, 2, nothing))
    end
end
