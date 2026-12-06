# julia -t auto OOTFigures.jl force [output.pdf]
# julia -t auto OOTFigures.jl trajectory [output.pdf]
if !isdefined(@__MODULE__, :OOT2DVisualizer)
    include(joinpath(@__DIR__, "OOT2DVisualizer.jl"))
end

module OOTFigures

using CairoMakie
using LinearAlgebra: norm
using Random: RandomDevice, Xoshiro
import ..OOT2DVisualizer as Viewer
import ..OOT

export grating_force_figure, trajectory_run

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
    grating_force_figure(; levels=49, show_sites=true, config=Viewer.dressed_baseline(), heading=nothing)

Render the tensor-on scattering force at rest and the bluest coupled cooling
line using the same dressed-state calculation and grating plane as the 2D viewer.
"""
function grating_force_figure(; levels=49, show_sites=true, config=Viewer.dressed_baseline(), heading=nothing)
    levels >= 2 || throw(ArgumentError("levels must be at least 2"))
    sites = Viewer.dressed_sites(config, true)
    plane = Viewer.site_display_plane(sites, Viewer.central_noise_widths(config.pairs), :grating)
    panel = Viewer.dressed_plane_panel(config, true, sites, plane, levels)

    fig = Figure(size=(1250, 560))
    u_label, v_label = map(s -> replace(s, " · " => "\n"), plane.labels)
    force_axis = Axis(fig[1, 1]; title="Scattering force · tensor on",
                      xlabel=u_label, ylabel=v_label, aspect=DataAspect())
    detuning_axis = Axis(fig[1, 3]; title="Bluest coupled line · tensor on",
                         xlabel=u_label, ylabel=v_label, aspect=DataAspect())
    peak = max(eps()*1e-24, maximum(norm, panel.forces))
    force_plot = heatmap!(force_axis, panel.u, panel.v, norm.(panel.forces).*1e24;
                          colorrange=(0., 1e24peak))
    Colorbar(fig[1, 2], force_plot; label="Projected force (10⁻²⁴ N)")

    ids = 1:max(1, levels÷12):levels
    origins = [Point2f(panel.u[i], panel.v[j]) for i in ids for j in ids]
    scale = 0.07e6*minimum(plane.bounds)/peak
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
    auxiliary_power = 1e3*OOT.TRANSVERSE_POWER/6
    cooling_waist = OOT.OOTPhysics.DEFAULT_COOLING_WAIST
    cooling_power = 1e6*OOT.OOTPhysics.DEFAULT_COOLING_SATURATION*
                    OOT.cooling_saturation_intensity*π*cooling_waist^2/2
    common = (
        wavelength_nm=("Auxiliary wavelength (nm)", 1e9*OOT.TRANSVERSE_WAVELENGTH),
        half_angle_mrad=("Crossing half-angle (mrad)", 1e3*OOT.TRANSVERSE_HALF_ANGLE),
        cooling_power_uW=("Cooling power per beam (µW)", round(cooling_power; digits=6)),
        cooling_waist_mm=("Cooling waist radius (mm)", 1e3*cooling_waist),
        detuning_kHz=("Bare cooling detuning (kHz)", 1e-3*OOT.TRANSVERSE_DETUNING),
    )
    if mode === :force
        return (; common..., waists=("Auxiliary waist radii (µm, comma-separated)", "100, 1600"),
            aux_waist_um=("Reference auxiliary waist (µm)", 1e6*OOT.TRANSVERSE_WAIST),
            aux_power_mW=("Auxiliary power per beam at reference waist (mW)", auxiliary_power),
            levels=("Grid points per axis", 49))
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
        save(path, fig; backend=CairoMakie)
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
                path = isnothing(output) ? joinpath(@__DIR__, "figures", "trajectory_$(run_result.seed).pdf") : output
                present(run_result.fig, path)
            else
                waists = parse.(Float64, split(p.waists, ','))
                all(w->isfinite(w) && w>0, (p.aux_waist_um,waists...)) ||
                    throw(ArgumentError("auxiliary waist radii must be positive and finite"))
                path = isnothing(output) ? joinpath(@__DIR__, "figures", "grating_force_tensor.pdf") : output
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
    1 <= length(ARGS) <= 2 && first(ARGS) in ("force", "trajectory") ||
        error("Usage: julia OOTFigures.jl {force|trajectory} [output.pdf]")
    import GLMakie
    GLMakie.activate!()
    OOTFigures.parameter_window(GLMakie, Symbol(first(ARGS)), get(ARGS, 2, nothing))
end
