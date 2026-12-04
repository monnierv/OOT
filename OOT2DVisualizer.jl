if !isdefined(@__MODULE__, :OOTPhysics)
    include(joinpath(@__DIR__, "OOTPhysics.jl"))
end
if !isdefined(@__MODULE__, :PolarizabilityExplorer)
    include(joinpath(@__DIR__, "PolarizabilityExplorer.jl"))
end

if !isdefined(@__MODULE__, :OOT)
    include(joinpath(@__DIR__, "OOT.jl"))
end

module OOT2DVisualizer

using CairoMakie
using LinearAlgebra
using Printf

export mirrored_pairs, plot_geometry_comparison, BeamPair, NormalBeamPair, Manifold, CoolingPair, evaluate, plot_viewer, plot_cooling_comparison, plot_polarization_comparison

using ..OOTPhysics
using ..OOTPhysics: KB, YB171_MASS, C0

using ..Atom: YB171
import ..PolarizabilityExplorer
import ..OOT
include("OOTPathNoise.jl")
include("OOTTransverseVisualizer.jl")
include("OOTWavelengthStudy.jl")
include("OOTDressedVisualizer.jl")
include("OOTDressedRobustness.jl")

"""Compare local scattering forces at rest for the selected and Cartesian cooling axes."""
function plot_cooling_comparison(data, pairs, ground, excited, cooling; mass=YB171_MASS, show_sites=true)
    layouts = (cooling, cartesian_cooling(cooling))
    titles = ("Selected cooling axes", "Cartesian cooling axes")
    return plot_scattering_comparison((data,data), (pairs,pairs), ground, excited, layouts, titles; mass, show_sites)
end

"""Compare s/p and matched 45° auxiliary polarizations with the same cooling beams."""
function plot_polarization_comparison(data, pairs, ground, excited, cooling; mass=YB171_MASS, show_sites=true)
    pair_sets = (map(p -> with_polarization(p,false), pairs),
                 map(p -> with_polarization(p,true), pairs))
    bounds = (first(data.xs),last(data.xs),first(data.zs),last(data.zs))
    grids = map(p -> sample_grid(p, ground, excited, bounds, size(data.grid)), pair_sets)
    return plot_scattering_comparison(grids, pair_sets, ground, excited, (cooling,cooling),
                                      ("Orthogonal linear (s/p)", "Matched 45° linear"); mass, show_sites)
end

function plot_geometry_comparison(data, original, mirrored, ground, excited, cooling; mass=YB171_MASS, show_sites=true)
    bounds = (first(data.xs),last(data.xs),first(data.zs),last(data.zs))
    pair_sets = (original, mirrored)
    grids = map(p -> sample_grid(p, ground, excited, bounds, size(data.grid)), pair_sets)
    return plot_scattering_comparison(grids, pair_sets, ground, excited, (cooling,cooling),
                                      ("Original", "Mirrored"); mass, diagnostics=true, show_sites)
end

function plot_scattering_comparison(grids, pair_sets, ground, excited, layouts, titles; mass, diagnostics=false, show_sites=true)
    data = first(grids)
    scattering = map(grids, layouts) do grid, layout
        sample_scattering(grid, excited, layout)
    end
    force_grids = map(result -> result.forces, scattering)
    curls = map(result -> result.curls, scattering)
    roots = map(grids, pair_sets, layouts, force_grids) do grid, pairs, layout, forces
        scattering_equilibria(grid, pairs, ground, excited, layout, forces; mass)
    end
    dimensionality = any(layout -> any(p -> p.along_y, layout), layouts) ? "3D stability at y = 0" : "In-plane stability"
    fig = Figure(size=diagnostics ? (1400, 1080) : (1450, 800))
    peak = maximum(grid -> maximum(norm, grid), force_grids)
    peak = iszero(peak) ? 1e-24 : peak
    stride_x = arrow_indices(data.xs, SCATTERING_ARROW_DENSITY)
    stride_z = arrow_indices(data.zs, SCATTERING_ARROW_DENSITY)
    arrow_scale = min(last(data.xs)-first(data.xs), last(data.zs)-first(data.zs))/49
    for (column, title) in enumerate(titles)
        found = roots[column]
        stable = filter(root -> root.stable, found)
        others = filter(root -> !root.stable, found)
        ax = Axis(fig[1,column]; xlabel="x (μm)", ylabel="z (μm)", aspect=DataAspect(),
                  title="$title · $(length(stable)) stable / $(length(found)) resolved")
        forces = force_grids[column]
        hm = heatmap!(ax, data.xs, data.zs, norm.(forces).*1e24; colorrange=(0,peak*1e24))
        origins = [Point2f(data.xs[i],data.zs[j]) for i in stride_x for j in stride_z]
        directions = [Vec2f((forces[i,j].*(arrow_scale/peak))...) for i in stride_x for j in stride_z]
        arrows2d!(ax, origins, directions; color=:white, shaftwidth=0.9, tipwidth=4, tiplength=4)
        for (points, marker, color) in ((stable,:circle,:white),(others,:xcross,:orange))
            isempty(points) && continue
            scatter!(ax, [Point2f((r.position .* 1e6)...) for r in points];
                     marker, color, strokecolor=:black, strokewidth=1, markersize=9, visible=show_sites)
        end
        column == 2 && Colorbar(fig[1,3], hm; label="Scattering force magnitude (10⁻²⁴ N)")
    end
    if diagnostics
        fields = map(grid -> map(p -> norm(p.excited.field)*1e6, grid.grid), grids)
        scaled_curls = map(a -> a .* 1e24, curls)
        for (row, arrays, units, signed) in ((2,fields,"Excited |B| (μT)",false),
                                            (3,scaled_curls,"(∇ × F)ᵧ (10⁻²⁴ N/m)",true))
            limit = maximum(a -> maximum(abs,a), arrays)
            limit = iszero(limit) ? 1.0 : limit
            for column in 1:2
                ax = Axis(fig[row,column]; xlabel="x (μm)", ylabel="z (μm)", aspect=DataAspect())
                hm = heatmap!(ax, data.xs, data.zs, arrays[column];
                              colorrange=(signed ? -limit : 0.0,limit),
                              colormap=signed ? :balance : :viridis)
                if row == 2
                    arrows = arrow_data(grids[column], 4, :excited, force_grids[column])
                    arrows2d!(ax, arrows.origins, arrows.directions; color=:white, tipwidth=5)
                end
                column == 2 && Colorbar(fig[row,3],hm; label=units)
            end
        end
    end
    Label(fig[diagnostics ? 4 : 2,1:3], "$dimensionality · white circles: stable · orange crosses: unstable or marginal";
          fontsize=14)
    return (; fig, roots, force_grids, curls)
end

const VIEWS = ("Bₓ", "B𝓏", "|B|", "Field arrows", "Ground energy", "Excited energy",
               "Transition shift", "Bᵧ", "∂Bₓ/∂x", "∂Bᵧ/∂x", "∂B𝓏/∂x",
               "∂Bₓ/∂z", "∂Bᵧ/∂z", "∂B𝓏/∂z", "Scattering force",
               "Auxiliary intensity", "Optical spin x", "Optical spin y", "Optical spin z", "Scattering force curl (y)",
               "∂Bₓ/∂y", "∂Bᵧ/∂y", "∂B𝓏/∂y", "Out-of-plane scattering force", "Residual transverse field")
const SCATTERING_VIEW = 15
const SCATTERING_ARROW_DENSITY = 41

arrow_indices(axis, count) =
    round.(Int, range(1, length(axis); length=min(count, length(axis))))

function color_values(grid, mode, manifold, scattering, curls, force_y, residual, ground, excited)
    mode == SCATTERING_VIEW && return norm.(scattering) .* 1e24
    mode == 20 && return curls .* 1e24
    mode == 24 && return force_y .* 1e24
    mode == 25 && return residual .* (1e6*spin_to_field(manifold===:ground ? ground : excited))
    return map(grid) do point
        selected = getproperty(point, manifold)
        field = selected.field
        mode == 16 && return point.intensity
        mode >= 21 && return selected.field_grady[mode-20]
        mode >= 17 && return point.optical_spin[mode-16]
        mode >= 9 && return mode <= 11 ? selected.field_gradx[mode-8] : selected.field_gradz[mode-11]
        mode == 1 && return field[1]*1e6
        mode == 2 && return field[3]*1e6
        mode == 8 && return field[2]*1e6
        mode <= 4 && return norm(field)*1e6
        mode == 5 && return point.ground.energy/KB*1e6
        mode == 6 && return point.excited.energy/KB*1e6
        return point.shift
    end
end

function arrow_data(data, mode, manifold, scattering)
    xs, zs, grid = data.xs, data.zs, data.grid
    density = mode == SCATTERING_VIEW ? SCATTERING_ARROW_DENSITY : 17
    ix, iz = arrow_indices(xs, density), arrow_indices(zs, density)
    origins = Point2f[Point2f(xs[i], zs[j]) for i in ix for j in iz]
    vectors = map([(i,j) for i in ix for j in iz]) do (i, j)
        mode == SCATTERING_VIEW && return scattering[i,j]
        b = getproperty(grid[i,j], manifold).field
        return (b[1], b[3])
    end
    scale = min(xs[end]-xs[1], zs[end]-zs[1]) / (mode == SCATTERING_VIEW ? 49 : 26)
    peak = maximum(norm, vectors)
    directions = map(vectors) do v
        divisor = mode == 4 ? norm(v) : peak
        Vec2f((iszero(divisor) ? (0.0, 0.0) : v .* (scale/divisor))...)
    end
    return (; origins, directions)
end

read_values(box, count) = begin
    values = parse.(Float64, strip.(split(box.displayed_string[], ',')))
    length(values) == count || throw(ArgumentError("expected $count comma-separated values"))
    values
end

function pair_from_box(box)
    wavelength, p1, p2, w1, w2, angle, phase, x, z, orientation, order, matched = read_values(box, 12)
    order in (0,1) && matched in (0,1) ||
        throw(ArgumentError("p forward and matched must each be 0 or 1"))
    return BeamPair(; wavelength=wavelength*1e-9, powers=(p1,p2), waists=(w1*1e-3,w2*1e-3),
                    half_angle=angle, phase, center=(x*1e-6,z*1e-6), orientation,
                    p_forward=order == 1, matched=matched == 1)
end

function normal_pair_from_box(box)
    wavelength, p1, p2, w1, w2, phase, x, z = read_values(box, 8)
    return NormalBeamPair(; wavelength=wavelength*1e-9, powers=(p1,p2),
                          waists=(w1*1e-3,w2*1e-3), phase, center=(x*1e-6,z*1e-6))
end

function manifold_from_box(box)
    alpha, g, F, m, x, y, z = read_values(box, 7)
    return Manifold(; alpha_v=alpha, gF=g, F, mF=m, axis=(x,y,z))
end

pair_text(p) = join((p.wavelength*1e9, p.powers..., (w*1e3 for w in p.waists)...,
                     p.half_angle, p.phase, (x*1e6 for x in p.center)..., p.orientation,
                     Int(p.p_forward), Int(p.matched)), ", ")
normal_pair_text(p) = join((p.beam.wavelength*1e9, p.beam.powers...,
                           (w*1e3 for w in p.beam.waists)...,
                           p.beam.phase, (x*1e6 for x in p.beam.center)...), ", ")
manifold_text(m) = join((m.alpha_v, m.gF, m.F, m.mF, m.axis...), ", ")

"""Plot the selected trajectory configuration's full vector field on y=0."""
function plot_trap_field(config; resolution=151)
    trap = config.trap
    isnothing(trap) && throw(ArgumentError("enable the auxiliary trap to plot its fictitious field"))
    extent = 2e6*OOT.well_half_width(config)
    isfinite(extent) || throw(ArgumentError("a nonzero crossing angle is required"))
    xs = range(-extent,extent;length=resolution)
    grid = [OOT.trap_observables((x*1e-6,0.,z*1e-6),trap) for x in xs,z in xs]
    fig = Figure(size=(1000,800))
    xz = ("x (µm)","z (µm)")
    setup = GridLayout(fig[1,1:4])
    Label(setup[1,1],config.geometry===:transverse ? "Transverse · y = 0" : "Longitudinal · y = 0")
    manifold = Menu(setup[1,2];options=[("Excited manifold",:excited),("Ground manifold",:ground)],
                    default="Excited manifold")
    data = lift(manifold.selection) do state
        map(p->getproperty(p,state).field,grid)
    end
    for (i,label) in enumerate(("Bₓ (µT)","Bᵧ (µT)","B𝓏 (µT)","|B| (µT)"))
        row,col = fldmod1(i,2)
        ax = Axis(fig[row+1,2col-1];xlabel=xz[1],ylabel=xz[2],aspect=DataAspect())
        values = lift(fields->map(v->1e6*(i==4 ? norm(v) : v[i]),fields),data)
        limits = lift(values) do v
            peak = max(maximum(abs,v),eps())
            i==4 ? (0.,peak) : (-peak,peak)
        end
        hm = heatmap!(ax,xs,xs,values;colorrange=limits,colormap=i==4 ? :viridis : :balance)
        Colorbar(fig[row+1,2col],hm;label)
        if i==4
            ids = arrow_indices(xs,17)
            origins = [Point2f(xs[j],xs[k]) for j in ids for k in ids]
            directions = lift(data) do fields
                scale = 0.08extent/max(maximum(norm,fields),eps())
                [Vec2f(scale*fields[j,k][1],scale*fields[j,k][3]) for j in ids for k in ids]
            end
            arrows2d!(ax,origins,directions;color=:white)
        end
    end
    return (;fig,manifold,grid)
end

function plot_viewer(; pairs=DEFAULT_PAIRS, ground=DEFAULT_GROUND, excited=DEFAULT_EXCITED,
                     bounds=(-150.0,150.0,-150.0,150.0), resolution=(301,301),
                     active_pairs=ntuple(identity, length(pairs)), cooling=DEFAULT_COOLING,
                     show_comparison=display, show_settings=display, mirrored=true, y_half_angle=0.01, noise=PathNoise())
    if length(pairs) == 2
        pairs = (pairs..., NormalBeamPair())
    end
    length(pairs) == 3 && pairs[1] isa BeamPair && pairs[2] isa BeamPair &&
        pairs[3] isa NormalBeamPair ||
        throw(ArgumentError("viewer requires two in-plane pairs and a NormalBeamPair"))
    length(cooling) in (2,3) && all(p -> !p.along_y, cooling[1:2]) &&
        (length(cooling) == 2 || cooling[3].along_y) ||
        throw(ArgumentError("viewer requires two planar cooling pairs and an optional y pair"))
    fig = Figure(size=(1250, 730))
    sidebar = GridLayout(fig[1,1];valign=:top)
    plot_layout = GridLayout(fig[1,2])
    colsize!(fig.layout,1,Fixed(286))
    rowgap!(sidebar,3)
    menu_style = (;width=264,tellwidth=false,fontsize=14,textpadding=(8,10,4,4))
    for (row,label) in ((2,"Geometry"),(4,"View"),(6,"Manifold"),(8,"Active pairs"),(12,"Analysis"))
        Label(sidebar[row,1:2],label;halign=:left,fontsize=13)
    end
    comparison_actions = Menu(sidebar[13,1:2];menu_style...,
        options=[("Compare cooling axes",:cooling),("Compare polarizations",:polarization),
                 ("Compare geometries",:geometry),("Compare noise snapshot",:noise),
                 ("Path noise sweep",:noise_sweep),("Compare transverse",:transverse),
                 ("Compare 1478 nm wavelengths",:wavelengths),("Dressed static robustness",:robustness)],
        default="Compare polarizations")
    run_analysis = Button(sidebar[14,1:2];label="Open selected analysis",width=264,tellwidth=false)
    function on_analysis(f,action)
        on(run_analysis.clicks) do _
            comparison_actions.selection[]===action && f()
        end
    end
    settings_fig = Figure(size=(1200, 835))
    pair_options = [("Pair 1 only", (1,)), ("Pair 2 only", (2,)), ("Pair 3 only", (3,)),
                    ("Pairs 1 and 2", (1,2)), ("Pairs 1 and 3", (1,3)),
                    ("Pairs 2 and 3", (2,3)), ("All three pairs", (1,2,3))]
    selected = findfirst(option -> last(option) == active_pairs, pair_options)
    isnothing(selected) && throw(ArgumentError("active_pairs must be a nonempty ordered subset of (1, 2, 3)"))
    pair_menu = Menu(sidebar[9,1:2];menu_style..., options=pair_options, default=first(pair_options[selected]))
    geometry = Menu(sidebar[3,1:2];menu_style..., options=[("Original pairs",:original),("Mirrored Cartesian pairs",:mirrored),
                                       ("Transverse pairs · projected model",:transverse)],
                    default=mirrored ? "Mirrored Cartesian pairs" : "Original pairs")
    settings = Ref((; pairs=Tuple(pairs), ground, excited, y_half_angle, noise, offsets=(0.,0.,0.), mismatches=(0.,0.,0.), bounds=Float64.(Tuple(bounds)),
                     resolution=Int.(Tuple(resolution))))
    function sample_selection(settings, selection)
        if geometry.selection[]===:mirrored
            ideal = mirrored_pairs(settings.pairs; active_pairs=selection, settings.y_half_angle)
            active = shifted_paths(ideal,settings.noise)
        elseif geometry.selection[]===:transverse
            ideal = transverse_pairs(settings.pairs;active_pairs=selection,settings.y_half_angle)
            active = transverse_snapshot(ideal,settings.noise,settings.offsets,settings.mismatches)
        else
            active = ideal = map(i -> settings.pairs[i], selection)
        end
        sampled = sample_grid(active, settings.ground, settings.excited, settings.bounds, settings.resolution)
        residual = geometry.selection[]===:mirrored ? [residual_spin(active,x*1e-6,0.,z*1e-6) for x in sampled.xs,z in sampled.zs] :
                   zeros(size(sampled.grid))
        return (; sampled...,active,ideal,residual,settings.ground,settings.excited,
                noise_active=(settings.noise.enabled && geometry.selection[]===:mirrored) ||
                             geometry.selection[]===:transverse,
                transverse=geometry.selection[]===:transverse)
    end
    data = Observable{NamedTuple}(sample_selection(settings[], active_pairs))
    cooling_config = Observable{Union{NTuple{2,CoolingPair},NTuple{3,CoolingPair}}}(Tuple(cooling))
    view = Menu(sidebar[5,1:2];menu_style..., options=collect(zip(VIEWS, eachindex(VIEWS))), default=VIEWS[SCATTERING_VIEW])
    manifold = Menu(sidebar[7,1:2];menu_style..., options=[("Ground field", :ground), ("Excited field", :excited)],
                    default="Ground field")
    plot = Axis(plot_layout[1,1]; xlabel="x (μm)", ylabel="z (μm)", aspect=DataAspect())
    xs, zs = lift(p -> collect(p.xs), data), lift(p -> collect(p.zs), data)
    plotting_data = lift(data, cooling_config) do p, layout
        used = p.transverse ? oblique_cooling(p.ideal,p.ground,p.excited,layout) : layout
        result = sample_scattering(p, p.excited, used)
        (; p.xs, p.zs, p.grid, p.residual, p.ground, p.excited, scattering=result.forces, result.curls, result.force_y)
    end
    values = lift((p,m,s)->color_values(p.grid,m,s,p.scattering,p.curls,p.force_y,p.residual,p.ground,p.excited),
                  plotting_data, view.selection, manifold.selection)
    limits = lift(values, view.selection) do vals, mode
        extent = maximum(abs, vals)
        extent = iszero(extent) ? 1.0 : extent
        return mode in (3,4,SCATTERING_VIEW,16,25) ? (0.0,extent) : (-extent,extent)
    end
    palette = lift(m -> m in (3,4,SCATTERING_VIEW,16,25) ? :viridis : :balance, view.selection)
    hm = heatmap!(plot, xs, zs, values; colorrange=limits, colormap=palette)
    units = lift(view.selection) do m
        m == SCATTERING_VIEW && return "Scattering force at rest (10⁻²⁴ N)"
        m == 16 && return "Auxiliary intensity (W/m²)"
        17 <= m <= 19 && return "Normalized optical spin"
        m == 25 && return "Residual transverse field (µT)"
        m == 24 && return "Scattering Fᵧ (10⁻²⁴ N)"
        m == 20 && return "(∇ × F)ᵧ (10⁻²⁴ N/m)"
        m >= 9 && return "Signed magnetic field gradient (T/m)"
        (m <= 4 || m == 8) ? "Equivalent field (μT)" :
            m <= 6 ? "Vector Stark energy / kB (μK)" : "Differential frequency (Hz)"
    end
    Colorbar(plot_layout[1,2], hm; label=units)
    # Keep the origin and direction arrays in sync when the view changes density.
    # Two arrow plots let each recipe retain its own number of arrows.
    arrows = lift((p,s)->arrow_data(p,4,s,p.scattering), plotting_data, manifold.selection)
    arrows2d!(plot, lift(a->a.origins, arrows), lift(a->a.directions, arrows);
              visible=lift(==(4), view.selection),
              color=:white, shaftwidth=1.3, tipwidth=6, tiplength=6)
    scattering_arrows = lift(p -> arrow_data(p, SCATTERING_VIEW, :excited, p.scattering), plotting_data)
    arrows2d!(plot, lift(a->a.origins, scattering_arrows), lift(a->a.directions, scattering_arrows);
              visible=lift(==(SCATTERING_VIEW), view.selection),
              color=:white, shaftwidth=0.9, tipwidth=4, tiplength=4)

    noise_status = Label(plot_layout[2,1:2], ""; tellwidth=false, word_wrap=true, fontsize=13)
    show_sites = Toggle(sidebar[10,1];active=true)
    Label(sidebar[10,2],"Show sites";halign=:left)
    equilibrium_marker = Observable(Point2f[])
    scatter!(plot,equilibrium_marker;marker=:diamond,color=:orange,strokecolor=:black,strokewidth=1.5,markersize=12,visible=show_sites.active)
    onany(data,cooling_config;update=true) do p,layout
        if !p.noise_active
            equilibrium_marker[] = Point2f[]
            noise_status.text[] = ""
            return
        end
        used = p.transverse ? oblique_cooling(p.ideal,p.ground,p.excited,layout) : layout
        ideal = path_equilibrium(p.ideal,p.ground,p.excited,used)
        if !all(isfinite,ideal.position)
            equilibrium_marker[] = Point2f[]
            noise_status.text[] = "No isolated noiseless equilibrium resolved."
            return
        end
        widths = collect(central_noise_widths(p.ideal))[length(ideal.position)==3 ? [1,2,3] : [1,3]]
        shifted = central_noise_equilibrium(p.active,p.ground,p.excited,used,ideal,widths)
        if all(isfinite,shifted.position)
            x,z = first(shifted.position)*1e6,last(shifted.position)*1e6
            equilibrium_marker[] = [Point2f(x,z)]
            noise_status.text[] = @sprintf("%s equilibrium projected to xz · displacement %.4g µm · min stiffness %.4g N/m",
                shifted.stable ? "Stable" : "Unstable",1e6*norm(shifted.position-ideal.position),shifted.stiffness)
        else
            equilibrium_marker[] = Point2f[]
            noise_status.text[] = "No isolated center equilibrium resolved."
        end
    end

    controls = GridLayout(settings_fig[1,1:3])
    pair_label = "λ (nm), P₁, P₂ (W), w₁, w₂ (mm), θb, phase (rad), x, z (μm), rotation (rad), p forward, matched (0/1)"
    state_label = "αv (SI), gF, F, mF, bₓ, bᵧ, b𝓏"
    fields = (
        ("Pair 1 · " * pair_label, pair_text(pairs[1])),
        ("Pair 2 · " * pair_label, pair_text(pairs[2])),
        ("Pair 3 (±y) · λ (nm), P₁, P₂ (W), w₁, w₂ (mm), phase (rad), x, z (μm)", normal_pair_text(pairs[3])),
        ("Ground · " * state_label, manifold_text(ground)),
        ("Excited · " * state_label, manifold_text(excited)),
        ("Region · x min, x max, z min, z max (μm), Nx, Nz", join((bounds...,resolution...), ", ")),
    )
    boxes = map(enumerate(fields) |> collect) do (row,(label,value))
        Label(controls[row,1], label; halign=:left, fontsize=14)
        Textbox(controls[row,2]; stored_string=value, width=515)
    end
    Label(controls[7,1], "y grating half-angle (rad)"; halign=:left, fontsize=14)
    y_angle_box = Textbox(controls[7,2]; stored_string=string(y_half_angle), width=515)
    apply = Button(settings_fig[2,1]; label="Apply settings")
    status = Label(settings_fig[2,2:3], ""; tellwidth=false, halign=:left)
    on(pair_menu.selection) do selection
        data[] = sample_selection(settings[], selection)
    end
    on(_ -> (data[] = sample_selection(settings[], pair_menu.selection[])), geometry.selection)
    on(apply.clicks) do _
        try
            p = (pair_from_box(boxes[1]), pair_from_box(boxes[2]), normal_pair_from_box(boxes[3]))
            g, e = manifold_from_box(boxes[4]), manifold_from_box(boxes[5])
            region = read_values(boxes[6], 6)
            angle = only(read_values(y_angle_box, 1))
            0 <= angle <= π/2 || throw(ArgumentError("y half-angle must lie between 0 and π/2"))
            updated = (; pairs=p, ground=g, excited=e, y_half_angle=angle, noise=read_noise(),
                       offsets=Tuple(read_values(transverse_path_box,3)),
                       mismatches=Tuple(read_values(transverse_power_box,3))./100, bounds=Tuple(region[1:4]),
                       resolution=(Int(region[5]), Int(region[6])))
            all(x->isfinite(x) && abs(x)<=1,updated.mismatches) ||
                throw(ArgumentError("power mismatch must be between −100% and 100%"))
            all(isfinite,updated.offsets) || throw(ArgumentError("path offsets must be finite"))
            updated_grid = sample_selection(updated, pair_menu.selection[])
            selected_cooling = read_cooling()
            settings[] = updated
            data[] = updated_grid
            cooling_config[] = selected_cooling
            autolimits!(plot)
            status.text[] = ""
        catch err
            status.text[] = sprint(showerror, err)
        end
    end
    cooling_controls = GridLayout(settings_fig[3,1:3])
    cooling_boxes = map(enumerate(cooling[1:2]) |> collect) do (i, pair)
        Label(cooling_controls[i,1], "556 nm pair $i · angle (°), forward helicity ±1, detuning (kHz), peak intensity (W/m²)";
              halign=:left, fontsize=14)
        Textbox(cooling_controls[i,2]; width=340,
            stored_string=join((rad2deg(pair.orientation), pair.helicity, pair.detuning/(2π*1000), pair.intensity), ", "))
    end
    y_pair = length(cooling) == 3 ? cooling[3] : CoolingPair(along_y=true)
    Label(cooling_controls[3,1], "556 nm pair ±y · forward helicity ±1, detuning (kHz), peak intensity (W/m²)";
          halign=:left, fontsize=14)
    y_cooling_box = Textbox(cooling_controls[3,2]; width=340,
        stored_string=join((y_pair.helicity, y_pair.detuning/(2π*1000), y_pair.intensity), ", "))
    y_cooling_menu = Menu(cooling_controls[3,3]; options=[("Off",false),("On",true)],
                          default=length(cooling) == 3 ? "On" : "Off")
    function read_cooling()
        planar = Tuple(map(cooling_boxes, cooling[1:2]) do box, pair
            angle, helicity, detuning, intensity = read_values(box, 4)
            CoolingPair(; orientation=deg2rad(angle), helicity=Int(helicity),
                        detuning=2π*1000*detuning, intensity, pair.waist)
        end)
        y_cooling_menu.selection[] || return planar
        helicity, detuning, intensity = read_values(y_cooling_box, 3)
        return (planar..., CoolingPair(; along_y=true, helicity=Int(helicity),
                                      detuning=2π*1000*detuning, intensity, waist=y_pair.waist))
    end
    noise_controls = GridLayout(settings_fig[4,1:3])
    noise_mode = Menu(noise_controls[1,1]; options=[("Path noise off",false),("Path noise on",true)],
                      default=noise.enabled ? "Path noise on" : "Path noise off")
    noise_axes = [("All axes",0),("x grating",1),("y grating",2),("z grating",3)]
    noise_axis = Menu(noise_controls[1,2]; options=noise_axes,default=first(noise_axes[noise.axis+1]))
    noise_box = Textbox(noise_controls[1,3]; width=405,stored_string=join(
        (noise.common_offset,noise.mismatch_offset,noise.common_amplitude,noise.mismatch_amplitude,
         noise.frequency,noise.time,noise.phase),", "))
    Label(noise_controls[2,1:4],
        "Common offset, mirror mismatch offset, common amplitude, mismatch amplitude (nm), frequency (Hz), time (s), mismatch phase (rad)";
        fontsize=13)
    Label(noise_controls[3,1], "Transverse x,y,z offsets (nm)")
    transverse_path_box = Textbox(noise_controls[3,2];stored_string="0, 0, 0",width=140)
    Label(noise_controls[3,3], "Within-pair power mismatch x,y,z (%)")
    transverse_power_box = Textbox(noise_controls[3,4];stored_string="0, 0, 0",width=140)
    function read_noise()
        v = read_values(noise_box,7)
        all(isfinite,v) && all(>=(0),v[3:6]) ||
            throw(ArgumentError("noise amplitudes, frequency and time must be finite and nonnegative"))
        return PathNoise(noise_mode.selection[],noise_axis.selection[],v...)
    end
    open_settings = Button(sidebar[11,1:2]; label="Parameters…",width=264,tellwidth=false)
    on(open_settings.clicks) do _
        show_settings(settings_fig)
    end
    comparison_status = Label(plot_layout[3,1:2], ""; tellwidth=false, halign=:left,
                              word_wrap=true,fontsize=13)
    function show_force_comparison(plotter)
        try
            config = read_cooling()
            cooling_config[] = config
            applied = settings[]
            active = map(i -> applied.pairs[i], pair_menu.selection[])
            if geometry.selection[]===:transverse && plotter===plot_cooling_comparison
                throw(ArgumentError("use Compare transverse for the three rotated cooling axes"))
            end
            if plotter === plot_geometry_comparison || (plotter === plot_cooling_comparison && geometry.selection[]===:mirrored)
                mirrored_active = mirrored_pairs(applied.pairs; active_pairs=pair_menu.selection[], applied.y_half_angle)
                mirrored_active = shifted_paths(mirrored_active,applied.noise)
                comparison = plotter === plot_geometry_comparison ?
                    plotter(data[], active, mirrored_active, applied.ground, applied.excited, config;show_sites=show_sites.active) :
                    plotter(data[], mirrored_active, applied.ground, applied.excited, config;show_sites=show_sites.active)
            else
                comparison = plotter(data[], active, applied.ground, applied.excited, config;show_sites=show_sites.active)
            end
            show_comparison(comparison.fig)
            comparison_status.text[] = ""
        catch err
            comparison_status.text[] = sprint(showerror, err)
        end
    end
    on_analysis(() -> show_force_comparison(plot_cooling_comparison),:cooling)
    on_analysis(() -> show_force_comparison(plot_polarization_comparison),:polarization)
    on_analysis(() -> show_force_comparison(plot_geometry_comparison),:geometry)
    on_analysis(:noise) do
        try
            p = data[]
            p.noise_active || throw(ArgumentError("select transverse pairs or enable path noise on mirrored pairs"))
            config = cooling_config[]
            config = p.transverse ? oblique_cooling(p.ideal,p.ground,p.excited,config) : config
            ideal = sample_grid(p.ideal,p.ground,p.excited,
                                (first(p.xs),last(p.xs),first(p.zs),last(p.zs)),size(p.grid))
            comparison = plot_scattering_comparison((ideal,p),(p.ideal,p.active),p.ground,p.excited,
                (config,config),("Noiseless","Current path offsets");mass=YB171_MASS,diagnostics=true,show_sites=show_sites.active)
            show_comparison(comparison.fig)
        catch err
            comparison_status.text[] = sprint(showerror,err)
        end
    end
    on_analysis(:noise_sweep) do
        try
            geometry.selection[]===:mirrored || throw(ArgumentError("select mirrored Cartesian pairs for the path-noise sweep"))
            applied = settings[]
            pairs = mirrored_pairs(applied.pairs;active_pairs=pair_menu.selection[],applied.y_half_angle)
            sweep = path_noise_sweep(pairs,applied.ground,applied.excited,read_cooling();axis=noise_axis.selection[])
            show_comparison(plot_noise_sweep(sweep))
            comparison_status.text[] = "Sweep uses zero static offset and tests the two noise modes separately."
        catch err
            comparison_status.text[] = sprint(showerror,err)
        end
    end
    on_analysis(:transverse) do
        try
            p = settings[]
            comparison = transverse_comparison(p.pairs,p.ground,p.excited,read_cooling();p.y_half_angle)
            result = plot_transverse_comparison(comparison,p.ground,p.excited;show_sites=show_sites.active)
            show_comparison(result.fig)
            show_comparison(plot_transverse_robustness(robustness_rows(comparison,p.ground,p.excited)))
            report_transverse_comparison(comparison,result.summaries,p.excited)
            comparison_status.text[] = @sprintf("Matched transverse power %.3g%%. See terminal for 3D and beat diagnostics.",100comparison.factor)
        catch err
            comparison_status.text[] = sprint(showerror,err)
        end
    end
    Label(settings_fig[5,1], "Wavelength comparison bare detuning (kHz)")
    study_detuning = Textbox(settings_fig[5,2]; stored_string="120",width=100)
    on_analysis(:wavelengths) do
        try
            p = settings[]
            bare_hz = 1000*only(read_values(study_detuning,1))
            study = plot_wavelength_study(; sources=p.pairs,g=p.ground,e=p.excited,
                                            cooling=read_cooling(),p.y_half_angle,bare_hz)
            show_comparison(study.fig)
            comparison_status.text[] = "Wavelength comparison complete. See terminal for 3D diagnostics."
        catch err
            comparison_status.text[] = sprint(showerror,err)
        end
    end
    dressed_button = Button(sidebar[1,1:2]; label="Transverse · force planes",width=264,tellwidth=false)
    on(dressed_button.clicks) do _
        try
            result = plot_dressed_comparison(;show_sites=show_sites.active)
            show_comparison(result.fig)
            comparison_status.text[] = "Dressed-state comparison complete. See terminal for stability and escape work."
        catch err
            comparison_status.text[] = sprint(showerror,err)
        end
    end
    on_analysis(:robustness) do
        comparison_status.text[] = "Running dressed-state robustness sweep…"
        @async try
            result = plot_dressed_robustness()
            show_comparison(result.fig)
            comparison_status.text[] = "Static robustness sweep complete. See terminal for the case counts."
        catch err
            comparison_status.text[] = sprint(showerror,err)
        end
    end
    Label(plot_layout[4,1:2], "Scattering at zero velocity with cross-saturated rates.";
          fontsize=13,tellwidth=false)
    return (; fig, settings_fig, open_settings, view, manifold, pair_menu, data, boxes, apply,
            status, cooling_boxes, y_cooling_box, y_cooling_menu, geometry, y_angle_box,
            comparison_status, noise_mode, noise_axis, noise_box, noise_status, equilibrium_marker,
            show_sites, transverse_path_box, transverse_power_box, study_detuning, dressed_button,
            comparison_actions, run_analysis, sidebar, plot)
end

end

if abspath(PROGRAM_FILE) == (@__FILE__) || (isinteractive() && basename(PROGRAM_FILE)!="OOT.jl")
    import GLMakie
    GLMakie.activate!()
    settings_screen = Ref{Union{Nothing,GLMakie.Screen}}(nothing)
    function show_settings_window(figure)
        existing = settings_screen[]
        if isnothing(existing) || !isopen(existing)
            settings_screen[] = display(GLMakie.Screen(; title="OOT 2D Parameters"), figure)
        else
            GLMakie.GLFW.ShowWindow(existing.glscreen)
        end
    end
    panel = OOT2DVisualizer.plot_viewer(
        show_settings=show_settings_window,
        show_comparison=figure -> display(GLMakie.Screen(; title="556 nm scattering force"), figure))
    screen = display(GLMakie.Screen(; title="OOT 2D Vector Stark Viewer"), panel.fig)
    isinteractive() || wait(screen)
end
