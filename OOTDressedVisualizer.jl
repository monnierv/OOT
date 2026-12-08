# Stationary internal-state scattering for the transverse visualizer baseline.
function dressed_baseline(simulation=OOT.initialize_oot(;geometry=:transverse))
    trap = simulation.trap
    g,e = DEFAULT_GROUND,trap.excited
    pairs,alphas = trap.pairs,trap.pair_responses
    R = hcat([collect(a./norm(a)) for a in OOTPhysics.COOLING_AXES_3D]...)
    _,field = wavelength_field(pairs,alphas,g,e,(0.,0.,0.))
    gradient = field_gradient(field)
    beams = map(simulation.molasses_lasers) do laser
        (; direction=collect(OOT.laser_direction(laser)),dipole=OOT.cooling_dipole(laser;transverse=true),
           laser)
    end
    return (; pairs,alphas,g,e,beams,R,gradient)
end

function dressed_hamiltonians(config,r,tensor_enabled)
    map(h->h/(2π),OOT.transverse_hamiltonians(config.pairs,config.alphas,r,tensor_enabled))
end

function dressed_response(config,position,tensor_enabled,velocity=(0.,0.,0.); linear_model=false, detunings_only=false)
    H = OOT.transverse_hamiltonians(config.pairs,config.alphas,position,tensor_enabled)
    dressed = map(h->eigen(Hermitian(h)),H)
    g,e = dressed
    Γ = OOT.OpticalPumping.GAMMA
    low,high = Inf,-Inf
    A = map(config.beams) do beam
        delta = OOT.cooling_detuning(beam.laser,velocity)
        dipole = e.vectors' * beam.dipole * g.vectors
        for j in axes(dipole,2), i in axes(dipole,1)
            if abs2(dipole[i,j])>1e-10
                detuning = (delta-e.values[i]+g.values[j])/(2π)
                low = min(low,detuning)
                high = max(high,detuning)
            end
        end
        detunings_only && return nothing
        OOT.dressed_beam_operator!(beam.laser,dressed,dipole,delta,position)
    end
    detunings_only && return (low,high)
    angular_H = map(h->h-real(tr(h))/size(h,1)*I,H)
    emission = map(adjoint,A)
    G = OOT.lindblad_generator(angular_H,(A,(emission...,OOT.SPONTANEOUS_OPERATORS...)))
    # The trace-constrained stationary solution is unique with six active beams.
    # Lab-frame jump operators preserve unresolved coherences at degeneracies.
    row = zeros(ComplexF64,size(G,1)); row[[1,4,5,10,15,20]] .= 1
    rhs = zeros(ComplexF64,size(G,1)); rhs[end] = 1
    stationary = G ./ Γ
    stationary[end,:] = row
    state = stationary \ rhs
    ρg,ρe = reshape(state[1:4],2,2),reshape(state[5:20],4,4)
    recoil(beam) = OOTPhysics.HPLANCK*beam.laser.frequency/C0
    force = sum(recoil(beam)*(real(tr(a*ρg*a'))-real(tr(a'*ρe*a)))*beam.direction
                for (a,beam) in zip(A,config.beams))
    if linear_model
        # The trace pairing tr(Oρ) gives a linear force functional of vec(ρ).
        force_map = sum(recoil(beam)*beam.direction*
                        transpose(vcat(vec(transpose(a'*a)),-vec(transpose(a*a'))))
                        for (a,beam) in zip(A,config.beams))
        return (;generator=G,force_map,state)
    end
    return (;force,detuning=(low,high),excited_fraction=real(tr(ρe)))
end

function dressed_matrices(config,r,tensor_enabled; dx=2e-8,dv=2e-4)
    diff(i,h) = ntuple(j->i==j ? h : 0.,3)
    J = hcat(ntuple(3) do i
        step = diff(i,dx)
        (dressed_response(config,r.+step,tensor_enabled).force -
         dressed_response(config,r.-step,tensor_enabled).force)/(2dx)
    end...)
    D = -hcat(ntuple(3) do i
        step = diff(i,dv)
        (dressed_response(config,r,tensor_enabled,step).force -
         dressed_response(config,r,tensor_enabled,.-step).force)/(2dv)
    end...)
    return J,D
end

function dressed_coupled_growth(config,r,tensor_enabled)
    origin = dressed_response(config,r,tensor_enabled;linear_model=true)
    # Eliminate one density component using the fixed unit trace.
    embed = vcat(Matrix{Float64}(I,19,19),zeros(1,19))
    embed[end,[1,4,5,10,15]] .= -1
    M = zeros(ComplexF64,25,25)
    M[1:3,4:6] = Matrix{Float64}(I,3,3)
    M[4:6,7:end] = origin.force_map*embed/YB171_MASS
    M[7:end,7:end] = (origin.generator*embed)[1:19,:]
    for i in 1:6
        h = i<=3 ? 1e-8 : 1e-4
        Δ = ntuple(j->j==mod1(i,3) ? h : 0.,3)
        p,m = i<=3 ? (dressed_response(config,r.+Δ,tensor_enabled;linear_model=true),
                      dressed_response(config,r.-Δ,tensor_enabled;linear_model=true)) :
                     (dressed_response(config,r,tensor_enabled,Δ;linear_model=true),
                      dressed_response(config,r,tensor_enabled,.-Δ;linear_model=true))
        M[4:6,i] = ((p.force_map-m.force_map)*origin.state)/(2h*YB171_MASS)
        M[7:end,i] = ((p.generator-m.generator)*origin.state)[1:19]/(2h)
    end
    return maximum(real,eigvals(M))
end

function dressed_equilibrium(config,tensor_enabled,widths; center=(0.,0.,0.), guess=center, required=true)
    r = guess
    for _ in 1:25
        F = dressed_response(config,r,tensor_enabled).force
        norm(F)<1e-32 && return r
        J,_ = dressed_matrices(config,r,tensor_enabled)
        minimum(svdvals(J))>1e-26 || break
        step = J\F
        r = r .- step .* min(1.,minimum(widths)/(4norm(step)))
        all(abs.(OOTPhysics.grating_components(config.pairs,r.-center)).<widths) || break
    end
    required && error("No central equilibrium found for tensor=$(tensor_enabled)")
    return nothing
end

function dressed_escape(config,r,axis,widths,tensor_enabled; center=(0.,0.,0.), nodes=201)
    components = OOTPhysics.grating_components(config.pairs,axis)
    offset = OOTPhysics.grating_components(config.pairs,r.-center)
    exit_distance = minimum((widths[i]-sign(components[i])*offset[i])/abs(components[i])
                            for i in 1:3 if abs(components[i])>1e-12)
    xs = range(0.,exit_distance;length=nodes)
    projected = [dot(axis,dressed_response(config,r.+x.*axis,tensor_enabled).force) for x in xs]
    work = cumsum(-step(xs)/2 .* (projected[1:end-1]+projected[2:end]))/OOTPhysics.KB*1e6
    # Report the maximum integrated work along this ray inside the cell.
    return max(0.,maximum(work))
end

function dressed_metrics(config,tensor_enabled; nodes=17)
    widths = central_noise_widths(config.pairs)
    r = dressed_equilibrium(config,tensor_enabled,widths)
    J,D = dressed_matrices(config,r,tensor_enabled)
    Jfine,Dfine = dressed_matrices(config,r,tensor_enabled;dx=1e-8,dv=1e-4)
    stiffness = eigen(Symmetric(-(J+J')/2))
    axes = stiffness.vectors
    M = [zeros(3,3) Matrix{Float64}(I,3,3); J/YB171_MASS -D/YB171_MASS]
    modes = eigvals(M)
    work = [dressed_escape(config,r,sign*axes[:,i],widths,tensor_enabled)
            for i in 1:3, sign in (-1,1)]
    grid_axes = map(w->range(-w,w;length=nodes),widths)
    grid = [dressed_response(config,OOTPhysics.grating_position(config.pairs,pos),tensor_enabled) for pos in Iterators.product(grid_axes...)]
    return (; r,J,D,stiffness=stiffness.values,axes,damping=diag(axes'*D*axes),
              growth=maximum(real,modes),coupled_growth=dressed_coupled_growth(config,r,tensor_enabled),work,
              force_error=norm(dressed_response(config,r,tensor_enabled).force),
              derivative_error=(norm(Jfine-J)/norm(Jfine),norm(Dfine-D)/norm(Dfine)),
              center_detuning=dressed_response(config,r,tensor_enabled).detuning,
              cell_detuning=(minimum(p->first(p.detuning),grid),maximum(p->last(p.detuning),grid)),
              peak_force=maximum(p->norm(p.force),grid))
end

# Seed the central root and the 26 adjacent grating cells. Classify only
# roots of the full force using the coupled internal/mechanical system.
function dressed_sites(config, tensor_enabled)
    widths = central_noise_widths(config.pairs)
    sites = NamedTuple[]
    for offset in Iterators.product(-1:1,-1:1,-1:1)
        seed = OOTPhysics.grating_position(config.pairs,(2 .* widths) .* offset)
        r = dressed_equilibrium(config,tensor_enabled,widths;center=seed,required=false)
        isnothing(r) && continue
        any(s->norm(s.position.-r)<1e-8,sites) && continue
        growth = dressed_coupled_growth(config,r,tensor_enabled)
        push!(sites,(;position=r,growth,stable=growth<0.))
    end
    return sort!(sites;by=s->norm(s.position))
end

function site_display_plane(sites,widths,mode)
    origin = isempty(sites) ? zeros(3) : collect(first(sites).position)
    if mode===:cartesian
        return (;origin=zeros(3),axes=[1. 0.; 0. 0.; 0. 1.],
                bounds=(widths[1],widths[3]),labels=("x (µm)","z (µm)"))
    end
    # A [100]/[011] grating-lattice section includes sites with nonzero y
    # and z. Anchor it to the solved roots, including envelope displacements.
    neighbors = [collect(s.position)-origin for s in sites[2:end] if s.stable]
    x_axis = collect(OOTPhysics.to_cooling_frame((1.,0.,0.)))
    x_order = sort(neighbors;by=v->(-dot(x_axis,v)/norm(v),norm(v)))
    first_dir = isempty(x_order) ? x_axis : normalize(first(x_order))
    others = filter(v->norm(cross(first_dir,v))/norm(v)>0.25,neighbors)
    diagonal = collect(OOTPhysics.to_cooling_frame((0.,1.,1.)))./sqrt(2)
    sort!(others;by=v->(-dot(diagonal,v)/norm(v),norm(v)))
    reference = if isempty(others)
        abs(dot(first_dir,diagonal)) < 0.9 ? diagonal : x_axis
    else
        first(others)
    end
    second_dir = normalize(reference-dot(reference,first_dir)*first_dir)
    axes = hcat(first_dir,second_dir)
    normal = cross(first_dir,second_dir)
    in_plane = filter(v->abs(dot(normal,v))<1e-8,neighbors)
    bounds = ntuple(2) do i
        max(widths[i==1 ? 1 : 3],1.15*maximum(v->abs(dot(axes[:,i],v)),in_plane;init=0.))
    end
    direction_label(name,v) = name * " (µm) · " * string(Tuple(round.(v;digits=3))) * " in cooling frame (x,y,z)"
    return (;origin,axes,bounds,labels=(direction_label("u",first_dir),direction_label("v",second_dir)))
end

function dressed_plane_panel(config,flag,sites,plane,levels)
    u,v = map(w->range(-w,w;length=levels),plane.bounds)
    normal = cross(plane.axes[:,1],plane.axes[:,2])
    point(q) = Tuple(plane.origin+plane.axes*collect(q))
    sample(q) = dressed_response(config,point(q),flag)
    project(f) = plane.axes'*f
    panel = [sample((x,z)) for x in u,z in v]
    forces = map(p->project(p.force),panel)
    stable = [Tuple(plane.axes'*(collect(s.position)-plane.origin)) for s in sites if
              s.stable && abs(dot(normal,collect(s.position)-plane.origin))<1e-8]
    filter!(q->all(abs.(q).<=plane.bounds),stable)
    zeros_found = NamedTuple[]
    # Refine cells that bracket both projected components. Compare with the
    # independently solved 3D sites and inspect the force normal to the plane.
    for j in 1:levels-1, i in 1:levels-1
        patch = view(forces,i:i+1,j:j+1)
        all(k->minimum(f->f[k],patch)<=0<=maximum(f->f[k],patch),1:2) || continue
        q = [(u[i]+u[i+1])/2,(v[j]+v[j+1])/2]
        for _ in 1:15
            f = sample(q).force
            projected = project(f)
            if norm(projected)<1e-32
                if all(abs.(q).<=plane.bounds) && !any(s->norm(q.-s)<1e-8,stable) &&
                   !any(zero->norm(q.-zero.q)<1e-8,zeros_found)
                    normal_force = dot(normal,f)
                    if abs(normal_force)<1e-32 && dressed_coupled_growth(config,point(q),flag)<0.
                        push!(stable,Tuple(q))
                    else
                        push!(zeros_found,(;q=Tuple(q),normal_force))
                    end
                end
                break
            end
            J,_ = dressed_matrices(config,point(q),flag)
            Jplane = plane.axes'*J*plane.axes
            minimum(svdvals(Jplane))>1e-26 || break
            q -= Jplane\projected
            all(abs.(q).<=plane.bounds) || break
        end
    end
    return (;u=u.*1e6,v=v.*1e6,panel,forces,stable,zeros_found)
end

function plot_dressed_comparison(; levels=49,nodes=17,show_sites=true,display_plane=:grating)
    display_plane in (:grating,:cartesian) || throw(ArgumentError("invalid display plane"))
    config = dressed_baseline()
    flags = (false,true)
    metrics = map(flag->dressed_metrics(config,flag;nodes),flags)
    sites = map(flag->dressed_sites(config,flag),flags)
    fig = Figure(size=(1270,860))
    chooser = Menu(fig[1,1:4];options=[("Grating-aligned site plane",:grating),("Cartesian xz at y = 0",:cartesian)],
                   default=display_plane===:grating ? "Grating-aligned site plane" : "Cartesian xz at y = 0")
    plane = lift(mode->site_display_plane(sites[2],central_noise_widths(config.pairs),mode),chooser.selection)
    panels = lift(plane) do p
        map((flag,roots)->dressed_plane_panel(config,flag,roots,p,levels),flags,sites)
    end
    peak = lift(panels) do panels
        max(eps()*1e-24,maximum(maximum(norm,p.forces) for p in panels))
    end
    det_limits = lift(p->extrema(last(v.detuning)/1e3 for panel in p for v in panel.panel),panels)
    for column in 1:2
        p = lift(p->p[column],panels)
        u,v = lift(p->p.u,p),lift(p->p.v,p)
        xlab,ylab = lift(p->p.labels[1],plane),lift(p->p.labels[2],plane)
        ax = Axis(fig[2,2column-1];title=column==1 ? "Tensor off" : "Tensor on",
                  xlabel=xlab,ylabel=ylab,aspect=DataAspect())
        hm = heatmap!(ax,u,v,lift(p->norm.(p.forces).*1e24,p);colorrange=lift(x->(0.,1e24x),peak))
        Colorbar(fig[2,2column],hm;label="Projected force (10⁻²⁴ N)")
        ids = 1:max(1,levels÷12):levels
        origins = lift(p->[Point2f(p.u[i],p.v[j]) for i in ids for j in ids],p)
        arrows = lift(p,peak,plane) do p,peak,plane
            scale = 0.07e6*minimum(plane.bounds)/peak
            [Vec2f((scale.*p.forces[i,j])...) for i in ids for j in ids]
        end
        arrows2d!(ax,origins,arrows;color=:white)
        stable = lift(p->Point2f[Point2f((1e6.*q)...) for q in p.stable],p)
        projected = lift(p->Point2f[Point2f((1e6.*z.q)...) for z in p.zeros_found if abs(z.normal_force)>=1e-32],p)
        unstable = lift(p->Point2f[Point2f((1e6.*z.q)...) for z in p.zeros_found if abs(z.normal_force)<1e-32],p)
        scatter!(ax,stable;color=:orange,marker=:diamond,visible=show_sites)
        scatter!(ax,projected;color=:transparent,strokecolor=:cyan,strokewidth=2,marker=:circle,visible=show_sites)
        scatter!(ax,unstable;color=:white,marker=:xcross,visible=show_sites)
        det = Axis(fig[3,2column-1];xlabel=xlab,ylabel=ylab,aspect=DataAspect())
        dm = heatmap!(det,u,v,lift(p->map(v->last(v.detuning)/1e3,p.panel),p);colorrange=det_limits)
        Colorbar(fig[3,2column],dm;label="Bluest coupled line (kHz)")
        on(p) do _
            autolimits!(ax)
            autolimits!(det)
        end
        println(column==1 ? "\nTensor off" : "\nTensor on")
        println(metrics[column])
        println("Stable 3D sites (x, y, z in µm)")
        foreach(s->println(1e6 .* s.position),filter(s->s.stable,sites[column]))
    end
    Legend(fig[4,1:4], [MarkerElement(marker=:diamond,color=:orange),
                       MarkerElement(marker=:circle,color=:transparent,strokecolor=:cyan,strokewidth=2),
                       MarkerElement(marker=:xcross,color=:white)],
           ["Stable 3D equilibrium","Projected zero with normal force","Other 3D force zero"];
           orientation=:horizontal,backgroundcolor=:gray25,labelcolor=:white)
    return (;fig,metrics,config,sites,chooser,plane,panels)
end


function report_transverse_trajectories(result)
    config = dressed_baseline(result.config)
    tensor_enabled = OOT.has_tensor(result.config.trap)
    sites = [s.position for s in dressed_sites(config,tensor_enabled) if s.stable]
    J,_ = dressed_matrices(config,(0.,0.,0.),tensor_enabled)
    axes = eigen(Symmetric(-(J+J')/2)).vectors
    summary = OOT.transverse_confinement(result,sites,axes)
    @printf("Neighboring stable cells: %d endpoint · %d held for final 50 ms · %d visited\n",
            summary.neighbor_endpoint,summary.neighbor_sustained,summary.neighbor_visited)
    @printf("Mechanical escape: %d/%d\n",summary.escaped,summary.n)
    for (label,cloud) in (("Initial",summary.initial),("Central endpoints",summary.central_cloud),
                          ("Neighbor endpoints relative to site",summary.neighbor_cloud),
                          ("Last recorded",summary.last_states))
        isnothing(cloud) && continue
        @printf("%s (n=%d) principal-axis T (µK): %.3g, %.3g, %.3g · RMS (µm): %.3g, %.3g, %.3g\n",
                label,cloud.n,(1e6.*cloud.temperature)...,(1e6.*cloud.rms)...)
    end
    return summary
end
