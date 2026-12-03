if !isdefined(@__MODULE__, :OOTPhysics)
    include(joinpath(@__DIR__, "OOTPhysics.jl"))
end

module OOT2DVisualizer

using CairoMakie
using LinearAlgebra

export mirrored_pairs, plot_geometry_comparison, BeamPair, NormalBeamPair, Manifold, CoolingPair, evaluate, plot_viewer, plot_cooling_comparison, plot_polarization_comparison

using ..OOTPhysics
using ..OOTPhysics: KB, YB171_MASS

"""Compare local scattering forces at rest for the selected and Cartesian cooling axes."""
function plot_cooling_comparison(data, pairs, ground, excited, cooling; mass=YB171_MASS)
    layouts = (cooling, cartesian_cooling(cooling))
    titles = ("Selected cooling axes", "Cartesian cooling axes")
    return plot_scattering_comparison((data,data), (pairs,pairs), ground, excited, layouts, titles; mass)
end

"""Compare s/p and matched 45° auxiliary polarizations with the same cooling beams."""
function plot_polarization_comparison(data, pairs, ground, excited, cooling; mass=YB171_MASS)
    pair_sets = (map(p -> with_polarization(p,false), pairs),
                 map(p -> with_polarization(p,true), pairs))
    bounds = (first(data.xs),last(data.xs),first(data.zs),last(data.zs))
    grids = map(p -> sample_grid(p, ground, excited, bounds, size(data.grid)), pair_sets)
    return plot_scattering_comparison(grids, pair_sets, ground, excited, (cooling,cooling),
                                      ("Orthogonal linear (s/p)", "Matched 45° linear"); mass)
end

function plot_geometry_comparison(data, original, mirrored, ground, excited, cooling; mass=YB171_MASS)
    bounds = (first(data.xs),last(data.xs),first(data.zs),last(data.zs))
    pair_sets = (original, mirrored)
    grids = map(p -> sample_grid(p, ground, excited, bounds, size(data.grid)), pair_sets)
    return plot_scattering_comparison(grids, pair_sets, ground, excited, (cooling,cooling),
                                      ("Original", "Mirrored"); mass, diagnostics=true)
end

function plot_scattering_comparison(grids, pair_sets, ground, excited, layouts, titles; mass, diagnostics=false)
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
                     marker, color, strokecolor=:black, strokewidth=1, markersize=9)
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
               "∂Bₓ/∂y", "∂Bᵧ/∂y", "∂B𝓏/∂y", "Out-of-plane scattering force")
const SCATTERING_VIEW = 15
const SCATTERING_ARROW_DENSITY = 41

arrow_indices(axis, count) =
    round.(Int, range(1, length(axis); length=min(count, length(axis))))

function color_values(grid, mode, manifold, scattering, curls, force_y)
    mode == SCATTERING_VIEW && return norm.(scattering) .* 1e24
    mode == 20 && return curls .* 1e24
    mode == 24 && return force_y .* 1e24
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

function plot_viewer(; pairs=DEFAULT_PAIRS, ground=DEFAULT_GROUND, excited=DEFAULT_EXCITED,
                     bounds=(-150.0,150.0,-150.0,150.0), resolution=(301,301),
                     active_pairs=ntuple(identity, length(pairs)), cooling=DEFAULT_COOLING,
                     show_comparison=display, show_settings=display, mirrored=true, y_half_angle=0.01)
    if length(pairs) == 2
        pairs = (pairs..., NormalBeamPair())
    end
    length(pairs) == 3 && pairs[1] isa BeamPair && pairs[2] isa BeamPair &&
        pairs[3] isa NormalBeamPair ||
        throw(ArgumentError("viewer requires two in-plane pairs and a NormalBeamPair"))
    length(cooling) in (2,3) && all(p -> !p.along_y, cooling[1:2]) &&
        (length(cooling) == 2 || cooling[3].along_y) ||
        throw(ArgumentError("viewer requires two planar cooling pairs and an optional y pair"))
    fig = Figure(size=(1450, 1000))
    settings_fig = Figure(size=(1200, 610))
    pair_options = [("Pair 1 only", (1,)), ("Pair 2 only", (2,)), ("Pair 3 only", (3,)),
                    ("Pairs 1 and 2", (1,2)), ("Pairs 1 and 3", (1,3)),
                    ("Pairs 2 and 3", (2,3)), ("All three pairs", (1,2,3))]
    selected = findfirst(option -> last(option) == active_pairs, pair_options)
    isnothing(selected) && throw(ArgumentError("active_pairs must be a nonempty ordered subset of (1, 2, 3)"))
    pair_menu = Menu(fig[1,3]; options=pair_options, default=first(pair_options[selected]))
    geometry = Menu(fig[1,4]; options=[("Original pairs",false),("Mirrored Cartesian pairs",true)],
                    default=mirrored ? "Mirrored Cartesian pairs" : "Original pairs")
    settings = Ref((; pairs=Tuple(pairs), ground, excited, y_half_angle, bounds=Float64.(Tuple(bounds)),
                     resolution=Int.(Tuple(resolution))))
    function sample_selection(settings, selection)
        active = geometry.selection[] ? mirrored_pairs(settings.pairs; active_pairs=selection, settings.y_half_angle) :
                 map(i -> settings.pairs[i], selection)
        return sample_grid(active, settings.ground, settings.excited, settings.bounds, settings.resolution)
    end
    data = Observable(sample_selection(settings[], active_pairs))
    cooling_config = Observable{Union{NTuple{2,CoolingPair},NTuple{3,CoolingPair}}}(Tuple(cooling))
    view = Menu(fig[1,1]; options=collect(zip(VIEWS, eachindex(VIEWS))), default=VIEWS[SCATTERING_VIEW])
    manifold = Menu(fig[1,2]; options=[("Ground field", :ground), ("Excited field", :excited)],
                    default="Ground field")
    plot = Axis(fig[2,1:2]; xlabel="x (μm)", ylabel="z (μm)", aspect=DataAspect())
    xs, zs = lift(p -> collect(p.xs), data), lift(p -> collect(p.zs), data)
    plotting_data = lift(data, cooling_config) do p, layout
        result = sample_scattering(p, settings[].excited, layout)
        (; p..., scattering=result.forces, result.curls, result.force_y)
    end
    values = lift((p,m,s)->color_values(p.grid,m,s,p.scattering,p.curls,p.force_y),
                  plotting_data, view.selection, manifold.selection)
    limits = lift(values, view.selection) do vals, mode
        extent = maximum(abs, vals)
        extent = iszero(extent) ? 1.0 : extent
        return mode in (3,4,SCATTERING_VIEW,16) ? (0.0,extent) : (-extent,extent)
    end
    palette = lift(m -> m in (3,4,SCATTERING_VIEW,16) ? :viridis : :balance, view.selection)
    hm = heatmap!(plot, xs, zs, values; colorrange=limits, colormap=palette)
    units = lift(view.selection) do m
        m == SCATTERING_VIEW && return "Scattering force at rest (10⁻²⁴ N)"
        m == 16 && return "Auxiliary intensity (W/m²)"
        17 <= m <= 19 && return "Normalized optical spin"
        m == 24 && return "Scattering Fᵧ (10⁻²⁴ N)"
        m == 20 && return "(∇ × F)ᵧ (10⁻²⁴ N/m)"
        m >= 9 && return "Signed magnetic field gradient (T/m)"
        (m <= 4 || m == 8) ? "Equivalent field (μT)" :
            m <= 6 ? "Vector Stark energy / kB (μK)" : "Differential frequency (Hz)"
    end
    Colorbar(fig[2,3], hm; label=units)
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
    Label(controls[7,1], "Mirrored y grating half-angle (rad)"; halign=:left, fontsize=14)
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
            updated = (; pairs=p, ground=g, excited=e, y_half_angle=angle, bounds=Tuple(region[1:4]),
                       resolution=(Int(region[5]), Int(region[6])))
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
    open_settings = Button(fig[3,1]; label="Parameters…")
    on(open_settings.clicks) do _
        show_settings(settings_fig)
    end
    compare = Button(fig[3,2]; label="Compare cooling axes")
    compare_polarization = Button(fig[3,3]; label="Compare polarizations")
    compare_geometry = Button(fig[3,4]; label="Compare geometries")
    comparison_status = Label(fig[4,1:3], ""; tellwidth=false, halign=:left)
    function show_force_comparison(plotter)
        try
            config = read_cooling()
            cooling_config[] = config
            applied = settings[]
            active = map(i -> applied.pairs[i], pair_menu.selection[])
            if plotter === plot_geometry_comparison || (plotter === plot_cooling_comparison && geometry.selection[])
                mirrored_active = mirrored_pairs(applied.pairs; active_pairs=pair_menu.selection[], applied.y_half_angle)
                comparison = plotter === plot_geometry_comparison ?
                    plotter(data[], active, mirrored_active, applied.ground, applied.excited, config) :
                    plotter(data[], mirrored_active, applied.ground, applied.excited, config)
            else
                comparison = plotter(data[], active, applied.ground, applied.excited, config)
            end
            show_comparison(comparison.fig)
            comparison_status.text[] = ""
        catch err
            comparison_status.text[] = sprint(showerror, err)
        end
    end
    on(_ -> show_force_comparison(plot_cooling_comparison), compare.clicks)
    on(_ -> show_force_comparison(plot_polarization_comparison), compare_polarization.clicks)
    on(_ -> show_force_comparison(plot_geometry_comparison), compare_geometry.clicks)
    Label(fig[5,1:3], "Scattering uses the excited-state field at zero velocity and cross-saturated rates.";
          fontsize=14)
    return (; fig, settings_fig, open_settings, view, manifold, pair_menu, data, boxes, apply,
            status, cooling_boxes, y_cooling_box, y_cooling_menu, compare, compare_polarization, compare_geometry, geometry, y_angle_box, comparison_status)
end

end

if abspath(PROGRAM_FILE) == (@__FILE__) || isinteractive()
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
