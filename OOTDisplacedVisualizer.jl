"""Static comparison of displaced circular beams and the transverse OOT."""
module OOTDisplacedVisualizer

include("OOT.jl")
using .OOT
using LinearAlgebra
using Printf
import CairoMakie as MK

const P = OOT.OOTPhysics
const TEMPLATES = (P.DEFAULT_GROUND,P.DEFAULT_EXCITED)
const AXES = P.COOLING_AXES_3D
const H = 2π*P.HBAR
const AXIS_NAMES = ("x","y","z")
const COLORS = (:firebrick,:royalblue,:seagreen)

function model(;wavelength=1479.734e-9,power=51.5e-3,waist=200e-6,separation=waist)
    all(x->isfinite(x)&&x>0,(wavelength,power,waist)) && isfinite(separation) && separation>=0 ||
        throw(ArgumentError("wavelength, power, and waist must be positive, and separation nonnegative"))
    pairs,alpha = OOT.transverse_setup(wavelength,OOT.TRANSVERSE_HALF_ANGLE,power;waist)
    axes = map(pairs) do p
        k = normalize(collect(p.propagation))
        u = normalize(collect(p.grating))
        @assert abs(dot(k,u))<1e-14
        (;k,u,v=cross(k,u))
    end
    # Distinct carriers remove all cross terms in the static beat average.
    tone_offsets = OOT.DISPLACED_TONE_OFFSETS_HZ
    offsets = collect(Iterators.flatten(tone_offsets))
    @assert allunique(offsets)
    tone_wavelengths = map(pair->map(f->P.C0/(P.C0/wavelength+f),pair),tone_offsets)
    models = (OOT.GROUND_POLARIZABILITY_MODEL,OOT.COOLING_VECTOR_TENSOR_MODEL)
    tone_alpha = map(pair->map(λ->map(m->OOT.PolarizabilityExplorer.polarizabilities(m,λ*1e9),models),pair),
                     tone_wavelengths)
    all(pair->all(beam->all(a->all(isfinite,values(a)),beam),pair),tone_alpha) ||
        throw(ArgumentError("an auxiliary tone lies inside the resonance exclusion"))
    return (;pairs,alpha,axes,waist,separation,power,wavelength,tone_offsets,tone_wavelengths,tone_alpha,helicities=(1,1,1))
end

function gaussians(m,i,r)
    (;k,u,v) = m.axes[i]
    x,y = dot(u,r),dot(v,r)
    a,b = x-m.separation/2,x+m.separation/2
    peak = 2 .* m.pairs[i].beam.powers ./ (π*m.waist^2)
    plus = peak[1]*exp(-2*(a^2+y^2)/m.waist^2)
    minus = peak[2]*exp(-2*(b^2+y^2)/m.waist^2)
    gradients = ((-4plus/m.waist^2).*(a.*u .+ y.*v),
                 (-4minus/m.waist^2).*(b.*u .+ y.*v))
    return (;plus,minus,gradients)
end

function sample(m,r,geometry,manifold;shifts=true,pair_ids=eachindex(m.pairs))
    r = Tuple(r)
    state = TEMPLATES[manifold]
    B = zeros(3)
    G = zeros(3,3)
    Q = zeros(3,3)
    scalar = 0.
    for i in pair_ids
        if geometry===:displaced
            a = gaussians(m,i,r)
            k = m.axes[i].k
            for (j,intensity,helicity) in ((1,a.plus,-1),(2,a.minus,1))
                alpha = m.tone_alpha[i][j][manifold]
                coefficient = m.helicities[i]*helicity*alpha.vector*P.vector_stark_scale(state.F)/(2P.MU_B*state.gF)
                B .+= (coefficient*intensity).*k
                G .+= coefficient.*(k*a.gradients[j]')
                shifts && (scalar += alpha.scalar*intensity)
                if shifts && state.F>=1
                    Q .+= (alpha.tensor*intensity).*(I/6-k*k'/2)
                end
            end
        elseif geometry===:angled
            alpha = m.alpha[i][manifold]
            coefficient = alpha.vector*P.vector_stark_scale(state.F)/(P.MU_B*state.gF)
            pair = m.pairs[i]
            a = P.pair_spin(pair,r...)
            shifts && (scalar += alpha.scalar*a.intensity)
            B .+= coefficient.*collect(a.spin)
            for j in 1:3
                G[:,j] .+= coefficient.*collect(a.gradients[j])
            end
            if shifts && state.F>=1
                Q .+= alpha.tensor .* P.polarization_quadrupole((pair,),r)
            end
        else
            throw(ArgumentError("unknown geometry"))
        end
    end
    scale = -1/(2P.C0*P.EPS0*H)
    tensor = if shifts && state.F>=1
        # Symmetrized spin products in the Cartesian frame. Their spectrum is
        # invariant under a common rotation of the operators and Q.
        eigvals(Hermitian(scale*sum(Q[i,j]*OOT.SPIN_QUADRUPOLES[i,j] for i in 1:3,j in 1:3)))
    else
        zeros(Int(2state.F+1))
    end
    return (;B,G,scalar_Hz=scale*scalar,tensor_Hz=tensor,Q)
end

function analytic_gradient(m,manifold)
    state = TEMPLATES[manifold]
    w,d = m.waist,m.separation
    return sum(eachindex(m.pairs)) do i
        weighted_intensity = sum(2m.pairs[i].beam.powers[j]*m.tone_alpha[i][j][manifold].vector/(π*w^2)
                                 for j in 1:2)
        scale = -m.helicities[i]*P.vector_stark_scale(state.F)/(2P.MU_B*state.gF)
        (;k,u) = m.axes[i]
        scale*(2d/w^2)*weighted_intensity*exp(-d^2/(2w^2))*(k*u')
    end
end

function diagnostics(m,geometry,manifold;nodes=33)
    center = sample(m,AXES[1].*0,geometry,manifold)
    δ = m.waist*1e-5
    fd = hcat([(sample(m,δ.*v,geometry,manifold;shifts=false).B-
                sample(m,-δ.*v,geometry,manifold;shifts=false).B)/(2δ) for v in AXES]...)
    tiny = eps(Float64)
    fd_error = norm(fd-center.G)/max(norm(center.G),tiny)
    analytical_error = geometry===:displaced ?
        norm(analytic_gradient(m,manifold)-center.G)/max(norm(center.G),tiny) : NaN
    # Fine axial sampling resolves the angled fringes over ±3 waist radii.
    period = minimum(p->p.beam.wavelength/(2sin(p.beam.half_angle)),m.pairs)
    axis_grid = range(0,3m.waist;length=max(601,ceil(Int,120m.waist/period)))
    linear = zeros(3)
    first_max = fill(NaN,3)
    axial_peak = 0.
    for (i,axis) in enumerate(AXES)
        response = [sample(m,v.*axis,geometry,manifold;shifts=false).B for v in axis_grid]
        slope = center.G[:,i]
        lin = findfirst(j->norm(response[j]-center.B-axis_grid[j]*slope)>
                          .1*axis_grid[j]*norm(slope)+1e-17,2:length(axis_grid))
        linear[i] = isnothing(lin) ? last(axis_grid) : axis_grid[lin]
        normB = norm.(response)
        axial_peak = max(axial_peak,maximum(normB))
        idx = findfirst(j->normB[j]>normB[j-1] && normB[j]>=normB[j+1],2:length(axis_grid)-1)
        isnothing(idx) || (first_max[i] = axis_grid[idx+1])
    end
    grid = range(-3m.waist,3m.waist;length=nodes)
    peak = maximum(norm(sample(m,(x,y,z),geometry,manifold;shifts=false).B)
                   for x in grid,y in grid,z in grid)
    return (;center,fd_error,analytical_error,singular=svdvals(center.G),linear,first_max,peak=max(peak,axial_peak))
end

const METRICS = (("Field magnitude",:magnitude),("Bₓ",:bx),("Bᵧ",:by),("B_z",:bz),
    ("Gradient norm",:gradient),("Scalar shift",:scalar),("Tensor eigenvalue span",:tensor),
    ("Lowest tensor level",:tensor_min),("Highest tensor level",:tensor_max),
    ("Gaussian I₊",:plus),("Gaussian I₋",:minus),("Gaussian difference",:difference))
const GRADIENTS = [("∂B_"*AXIS_NAMES[i]*"/∂"*AXIS_NAMES[j],(i,j)) for i in 1:3 for j in 1:3]

function quantity(s,metric)
    metric===:magnitude && return 1e6norm(s.B)
    metric===:bx && return 1e6s.B[1]
    metric===:by && return 1e6s.B[2]
    metric===:bz && return 1e6s.B[3]
    metric===:gradient && return norm(s.G)
    metric===:scalar && return s.scalar_Hz/1e3
    metric===:tensor_min && return first(s.tensor_Hz)/1e3
    metric===:tensor_max && return last(s.tensor_Hz)/1e3
    metric===:tensor && return (last(s.tensor_Hz)-first(s.tensor_Hz))/1e3
    return s.G[metric...]
end

function draw_geometry!(ax,m)
    L = 2e6m.waist
    for (i,a) in enumerate(m.axes), sign in (-1,1)
        center = sign*5e5m.separation.*a.u
        ends = [MK.Point3f((center+s*L.*a.k)...) for s in (-1,1)]
        MK.lines!(ax,ends;color=COLORS[i],linestyle=sign==1 ? :solid : :dash,linewidth=3)
        MK.scatter!(ax,[ends[2]];color=COLORS[i],markersize=7)
    end
    for a in AXES
        MK.lines!(ax,[MK.Point3f((-L.*a)...),MK.Point3f((L.*a)...)];color=:gray65,linewidth=2)
    end
end

function panel(m;plane=(1,2),metric=:magnitude,manifold=2,pair=1,nodes=nothing)
    maxextent = 2m.waist+m.separation/2
    period = minimum(p->p.beam.wavelength/(2sin(p.beam.half_angle)),m.pairs)
    nodes = isnothing(nodes) ? clamp(ceil(Int,10maxextent/period)+1,101,501) : nodes
    grid = range(-maxextent,maxextent;length=nodes)
    xy = 1e6 .* grid
    coordinate_axes,labels = if plane===:pair
        a = m.axes[pair]
        (a.u,a.v),("Pair u","Pair v")
    else
        u,v = plane
        (AXES[u],AXES[v]),(AXIS_NAMES[u],AXIS_NAMES[v])
    end
    u,v = coordinate_axes
    point(x,y) = Tuple(x .* u .+ y .* v)
    shifts = metric in (:scalar,:tensor,:tensor_min,:tensor_max)
    geometries = (:displaced,:angled)
    gaussian = metric in (:plus,:minus,:difference)
    grids = map(geometries) do geometry
        [sample(m,point(x,y),geometry,manifold;shifts) for x in grid,y in grid]
    end
    values = if gaussian
        map(geometries) do geometry
            [begin
                r = point(x,y)
                a,b = if geometry===:displaced
                    g = gaussians(m,pair,r)
                    g.plus,g.minus
                else
                    p = m.pairs[pair]
                    (k1,k2),_ = P.beam_geometry(p)
                    r1,r2 = P.pair_offsets(p,r,r.-p.center)
                    first(P.gaussian_at(p.beam,1,k1,r1)),first(P.gaussian_at(p.beam,2,k2,r2))
                end
                metric===:plus ? a : metric===:minus ? b : a-b
            end for x in grid,y in grid]
        end
    else
        map(g->map(s->quantity(s,metric),g),grids)
    end
    unit = gaussian ? "Intensity (W/m²)" :
        shifts ? "Shift (kHz)" :
        metric===:gradient || metric isa Tuple ? "Gradient (T/m)" : "Field (µT)"
    signed = metric in (:bx,:by,:bz,:difference,:scalar,:tensor_min,:tensor_max) || metric isa Tuple
    peak = max(maximum(x->maximum(abs,x),values),eps())
    colors = signed ? :balance : :viridis
    range_values = signed ? (-peak,peak) : (0.,peak)
    fig = MK.Figure(size=(1380,1050),fontsize=15)
    plots = map(eachindex(geometries)) do j
        ax = MK.Axis(fig[1,j];title=j==1 ? "Displaced circular pairs" : "Angled coherent pairs",
            xlabel=labels[1]*" (µm)",ylabel=labels[2]*" (µm)",aspect=MK.DataAspect())
        hm = MK.heatmap!(ax,xy,xy,values[j];colormap=colors,colorrange=range_values)
        if metric in (:magnitude,:bx,:by,:bz)
            # Identical arrow scale for both geometries.
            field_peak = max(maximum(g->maximum(s->norm(s.B),g),grids),eps())
            ids = 4:max(1,(nodes-8)÷10):nodes-3
            origins = [MK.Point2f(xy[i],xy[k]) for i in ids for k in ids]
            directions = [begin
                B = grids[j][i,k].B
                MK.Vec2f(((.19e6maxextent/field_peak).*(dot(B,u),dot(B,v)))...)
            end for i in ids for k in ids]
            MK.arrows2d!(ax,origins,directions;color=:white)
        end
        MK.limits!(ax,first(xy),last(xy),first(xy),last(xy))
        hm
    end
    MK.Colorbar(fig[1,3],first(plots);label=unit)
    scene = MK.Axis3(fig[1,4];title="Displaced auxiliary beams",
        xlabel="x (µm)",ylabel="y (µm)",zlabel="z (µm)",aspect=:data)
    MK.colgap!(fig.layout,3,54)
    draw_geometry!(scene,m)
    MK.Label(fig[2,1:4],"Colored lines: auxiliary pairs (+ solid, − dashed)   ·   Gray lines: cooling axes  •  Solid profiles: displaced   ·   Dashed profiles: angled")
    profile_grid = range(-maxextent,maxextent;length=601)
    profile_layout = fig[3,1:4] = MK.GridLayout()
    for (i,axis) in enumerate(AXES)
        ax = MK.Axis(profile_layout[1,i];title="Along "*AXIS_NAMES[i],ylabel="Field components (µT)")
        bx = MK.Axis(profile_layout[2,i];xlabel=AXIS_NAMES[i]*" (µm)",ylabel="Axial derivatives (T/m)")
        for geometry in geometries
            data = [sample(m,t.*axis,geometry,manifold;shifts=false) for t in profile_grid]
            ls = geometry===:displaced ? :solid : :dash
            for j in 1:3
                MK.lines!(ax,1e6.*profile_grid,[1e6d.B[j] for d in data];color=COLORS[j],linestyle=ls,
                          label=geometry===:displaced ? "B"*AXIS_NAMES[j] : nothing)
                MK.lines!(bx,1e6.*profile_grid,[d.G[j,i] for d in data];color=COLORS[j],linestyle=ls)
            end
        end
        i==1 && MK.axislegend(ax;position=:rt)
    end
    diag = map(g->diagnostics(m,g,manifold),geometries)
    fmt(v) = join([isfinite(x) ? @sprintf("%.3g",x) : "—" for x in v],", ")
    for (j,d) in enumerate(diag)
        txt = "Sampled peak |B| = "*fmt([d.peak*1e6])*" µT   ·   σ(G) = ["*fmt(d.singular)*"] T/m\n"*
            "G (T/m), rows x, y, z\n"*join(["    ["*fmt(row)*"]" for row in eachrow(d.center.G)],"\n")*"\n"*
            "Linear extent / first axial peak (µm): ["*fmt(1e6.*d.linear)*"] / ["*fmt(1e6.*d.first_max)*"]\n"*
            "Center scalar shift: "*fmt([d.center.scalar_Hz/1e3])*" kHz   ·   Tensor levels: ["*
            fmt(d.center.tensor_Hz./1e3)*"] kHz"
        span = j==1 ? (1:2) : (3:4)
        MK.Label(fig[4,span],txt;halign=:center,justification=:left,fontsize=13)
    end
    ratio = norm(diag[1].center.G)/max(norm(diag[2].center.G),eps())
    MK.Label(fig[5,1:4],"Central gradient norm ratio (displaced / angled): "*fmt([ratio])*
        "   ·   Displaced analytic / finite-difference relative errors: "*
        fmt([diag[1].analytical_error,diag[1].fd_error]);fontsize=13)
    return fig,diag
end

function displaced_hamiltonians(m,r)
    R = P.TRANSVERSE_Q
    map(1:2) do j
        a = sample(m,r,:displaced,j)
        state = TEMPLATES[j]
        spin = j==1 ? OOT.GROUND_SPIN : OOT.COOLING_SPIN
        B = P.to_grating_frame(a.B)
        Hlocal = (2π*a.scalar_Hz)*I + (state.gF*P.MU_B/P.HBAR)*sum(B[i]*spin[i] for i in 1:3)
        if j==2
            Q = R*a.Q*R'
            Hlocal -= sum(Q[i,k]*OOT.SPIN_QUADRUPOLES[i,k] for i in 1:3,k in 1:3)/(2P.C0*P.EPS0*P.HBAR)
        end
        Hlocal
    end
end

"""Verify distinct carriers between every independent optical group."""
function combined_beat_spacing(displaced,angled)
    displaced_frequencies = [P.C0/λ for λ in Iterators.flatten(displaced.tone_wavelengths)]
    angled_carriers = [P.C0/p.beam.wavelength for p in angled.pairs]
    independent = sort!([displaced_frequencies;angled_carriers])
    min_spacing = minimum(diff(independent))
    min_spacing >= OOT.MIN_CARRIER_SEPARATION_HZ ||
        throw(ArgumentError("combined model requires optical groups separated by at least $(round(OOT.MIN_CARRIER_SEPARATION_HZ/1e6,digits=2)) MHz"))
    return minimum(abs(f-g) for f in displaced_frequencies for g in angled_carriers)
end

function stationary_force(m,cooling,r,velocity=(0.,0.,0.);angled=nothing)
    Hlocal = if isnothing(m)
        collect(OOT.transverse_hamiltonians(angled.pairs,angled.alpha,r,true))
    else
        displaced_hamiltonians(m,r)
    end
    if !isnothing(m) && !isnothing(angled)
        # The two optical families have distinct carriers. Add Stark terms after
        # averaging each family independently, with no mixed field products.
        coherent_pairs = OOT.transverse_hamiltonians(angled.pairs,angled.alpha,r,true)
        Hlocal = map(+,Hlocal,collect(coherent_pairs))
    end
    dressed = map(h->eigen(Hermitian(h)),Hlocal)
    A = OOT.local_optical_operators(cooling,dressed,velocity,r)
    emission = map(adjoint,A)
    G = OOT.lindblad_generator(Hlocal,(A,(emission...,OOT.SPONTANEOUS_OPERATORS...)))
    ground,excited = OOT.lindblad_stationary(G)
    force = (0.,0.,0.)
    for (beam,a) in zip(cooling.molasses_lasers,A)
        net = real(tr(a*ground*a')-tr(a'*excited*a))
        force = force .+ (H*beam.frequency/P.C0*net).*OOT.laser_direction(beam)
    end
    return force
end

"""Static dressed-state scattering force projected onto the central grating plane."""
function scattering_figure(m=model();extent_um=200.,nodes=161,angled=nothing,
                           cooling=OOT.initialize_oot(;geometry=:transverse,auxiliary_wavelength=m.wavelength,
                               auxiliary_power=m.power,auxiliary_waist=m.waist))
    u = P.to_cooling_frame((1.,0.,0.))
    v = P.to_cooling_frame((0.,1.,1.))./sqrt(2)
    xy = range(-extent_um,extent_um;length=nodes)
    projected = Matrix{NTuple{2,Float64}}(undef,nodes,nodes)
    Threads.@threads for j in eachindex(xy)
        for i in eachindex(xy)
            r = 1e-6.*(xy[i].*u .+ xy[j].*v)
            f = stationary_force(m,cooling,r;angled)
            projected[i,j] = (dot(f,u),dot(f,v))
        end
    end
    magnitudes = map(f->hypot(f...),projected)
    peak = maximum(magnitudes)
    @assert isfinite(peak) && peak>0
    fig = MK.Figure(size=(720,660),fontsize=17)
    ax = MK.Axis(fig[1,1];title="In-plane scattering force",
                 xlabel="u = x₍g₎ (µm)",ylabel="v = (y₍g₎ + z₍g₎)/√2 (µm)",aspect=MK.DataAspect())
    hm = MK.heatmap!(ax,xy,xy,1e24.*magnitudes;colormap=:viridis)
    MK.Colorbar(fig[1,2],hm;label="Projected force magnitude (10⁻²⁴ N)")
    ids = 5:max(1,nodes÷19):nodes-4
    origins = [MK.Point2f(xy[i],xy[j]) for i in ids for j in ids]
    arrows = [MK.Vec2f(((.09extent_um/peak).*projected[i,j])...) for i in ids for j in ids]
    MK.arrows2d!(ax,origins,arrows;color=:white)
    MK.limits!(ax,first(xy),last(xy),first(xy),last(xy))
    return fig
end

"""Combine three displaced pairs with three independently coherent angled pairs."""
function combined_scattering_figure(;angled_waist=200e-6)
    displaced = model(;waist=500e-6,separation=200e-6)
    angled = model(;waist=angled_waist)
    println("Minimum displaced–angled beat frequency (MHz): ",combined_beat_spacing(displaced,angled)/1e6)
    origin = (0.,0.,0.)
    scalar_difference(m,g) = sample(m,origin,g,2).scalar_Hz-sample(m,origin,g,1).scalar_Hz
    scalar = scalar_difference(displaced,:displaced)+scalar_difference(angled,:angled)
    bare = -130e3+scalar
    # At these waists the steeper angled gradients determine the restoring helicities.
    cooling = OOT.initialize_oot(;geometry=:transverse,detuning=bare)
    du = 0.1e-6
    K = -hcat([collect(stationary_force(displaced,cooling,du.*a;angled) .-
                       stationary_force(displaced,cooling,-du.*a;angled))/(2du) for a in AXES]...)
    println("Bare cooling detuning (kHz): ",bare/1e3)
    println("Restoring stiffness eigenvalues (N/m): ",eigvals(Symmetric((K+K')/2)))
    return scattering_figure(displaced;angled,cooling,extent_um=200.)
end

function scattering_comparison(;extent_um=200.,nodes=161,displaced_power_scale=1.,log_force=false)
    displaced = model(;waist=500e-6,separation=200e-6,power=51.5e-3*displaced_power_scale)
    angled = model(;waist=100e-6)
    combined_beat_spacing(displaced,angled)
    origin = (0.,0.,0.)
    differential(m,g) = sample(m,origin,g,2).scalar_Hz-sample(m,origin,g,1).scalar_Hz
    δa,δd = differential(angled,:angled),differential(displaced,:displaced)
    u = P.to_cooling_frame((1.,0.,0.))
    v = P.to_cooling_frame((0.,1.,1.))./sqrt(2)
    grid = range(-extent_um,extent_um;length=nodes)
    cases = (("Angled only",nothing,angled,δa),("Displaced only",displaced,nothing,δd),
             ("Angled + displaced",displaced,angled,δa+δd))
    fields = map(cases) do (name,d,a,shift)
        cooling = OOT.initialize_oot(;geometry=:transverse,detuning=-130e3+shift)
        if isnothing(a)
            lasers = map(cooling.molasses_lasers) do b
                h = b.polarization===OOT.RIGHT_CIRCULAR ? OOT.LEFT_CIRCULAR : OOT.RIGHT_CIRCULAR
                OOT.LaserParams(b.frequency,b.intensity,b.direction,h;axis=b.axis,waist=b.waist,
                                propagation_axis=b.propagation_axis)
            end
            cooling = OOT.with_lasers(cooling,lasers)
        end
        f = Matrix{NTuple{2,Float64}}(undef,nodes,nodes)
        Threads.@threads for j in eachindex(grid)
            for i in eachindex(grid)
                r = 1e-6.*(grid[i].*u .+ grid[j].*v)
                force = stationary_force(d,cooling,r;angled=a)
                f[i,j] = (dot(force,u),dot(force,v))
            end
        end
        mag = map(x->1e24*hypot(x...),f)
        println(name," · bare detuning (kHz): ",(-130e3+shift)/1e3," · peak projected force (10⁻²⁴ N): ",maximum(mag))
        (;name,f,mag)
    end
    peak = maximum(a->maximum(a.mag),fields)
    floor_force = log_force ? peak/1000 : 0.
    fig = MK.Figure(size=(1380,490),fontsize=17)
    ids = 5:max(1,nodes÷17):nodes-4
    origins = [MK.Point2f(grid[i],grid[j]) for i in ids for j in ids]
    for (index,a) in enumerate(fields)
        ax = MK.Axis(fig[1,index];title=a.name,xlabel="u = x₍g₎ (µm)",
            ylabel=index==1 ? "v = (y₍g₎ + z₍g₎)/√2 (µm)" : "",aspect=MK.DataAspect())
        hm = MK.heatmap!(ax,grid,grid,max.(floor_force,a.mag);colormap=:viridis,
            colorrange=(floor_force,peak),colorscale=log_force ? log10 : identity)
        index==3 && MK.Colorbar(fig[1,4],hm;label="Projected scattering force (10⁻²⁴ N)",
                                     ticks=log_force ? MK.LogTicks(MK.WilkinsonTicks(4)) : MK.automatic)
        arrows = [begin
            f = a.f[i,j]
            amplitude = hypot(f...)
            MK.Vec2f((amplitude>0 ? (0.056extent_um/amplitude).*f : (0.,0.))...)
        end for i in ids for j in ids]
        MK.arrows2d!(ax,origins,arrows;color=(:white,.83))
        MK.limits!(ax,-extent_um,extent_um,-extent_um,extent_um)
    end
    return fig
end

function validate(m=model())
    offsets = sort!(collect(Iterators.flatten(m.tone_offsets)))
    @assert length(offsets)==6 && minimum(diff(offsets))==10e6
    @assert allunique(collect(Iterators.flatten(m.tone_wavelengths)))
    for manifold in 1:2
        state = TEMPLATES[manifold]
        r = (m.waist/3,m.waist/5,-m.waist/7)
        from_jones = zeros(3)
        for i in eachindex(m.axes)
            a = m.axes[i]
            eplus = (a.u+im*m.helicities[i]*a.v)/sqrt(2)
            eminus = conj(eplus)
            @assert abs(dot(a.k,eplus))<1e-14
            @assert isapprox(real.(im.*cross(conj(eplus),eplus)),-m.helicities[i].*a.k;atol=1e-14)
            I = gaussians(m,i,r)
            for (j,ε,intensity) in ((1,eplus,I.plus),(2,eminus,I.minus))
                spin = real.((im*intensity/2).*cross(conj(ε),ε))
                alpha = m.tone_alpha[i][j][manifold].vector
                coefficient = alpha*P.vector_stark_scale(state.F)/(P.MU_B*state.gF)
                from_jones .+= coefficient .* spin
            end
        end
        actual = sample(m,r,:displaced,manifold)
        @assert isapprox(actual.B,from_jones;rtol=1e-13,atol=1e-20)
        d = diagnostics(m,:displaced,manifold;nodes=9)
        @assert d.analytical_error<1e-12 && d.fd_error<1e-7
        manifold==1 && @assert all(iszero,actual.tensor_Hz)
        println("F = ",state.F,": vector sign and normalization verified; relative gradient error ",d.fd_error)
    end
end

function viewer(show_plot)
    settings = MK.Figure(size=(550,560))
    fields = Dict{Symbol,MK.Textbox}()
    specs = ((:waist,"Waist (µm)","200"),(:separation,"Separation (µm)","200"),
             (:power,"Total auxiliary power (mW)","51.5"),(:wavelength,"Nominal wavelength (nm)","1479.734"))
    for (i,(key,label,default)) in enumerate(specs)
        MK.Label(settings[i,1],label;halign=:left)
        fields[key] = MK.Textbox(settings[i,2];stored_string=default)
    end
    MK.Label(settings[5,1],"Waist presets (µm)";halign=:left)
    waists = MK.Menu(settings[5,2];options=["200","400","500","1000"])
    MK.on(waists.selection) do value
        fields[:waist].stored_string[] = value
        fields[:separation].stored_string[] = value
    end
    MK.Label(settings[6,1],"Plane";halign=:left)
    planes = MK.Menu(settings[6,2];options=[("xy",(1,2)),("xz",(1,3)),("yz",(2,3)),("Selected pair transverse plane",:pair)])
    MK.Label(settings[7,1],"Manifold";halign=:left)
    manifolds = MK.Menu(settings[7,2];options=[("³P₁ F = 3/2",2),("¹S₀ F = 1/2",1)])
    MK.Label(settings[8,1],"Overlay";halign=:left)
    metrics = MK.Menu(settings[8,2];options=[METRICS...;GRADIENTS...])
    MK.Label(settings[9,1],"Intensity pair";halign=:left)
    pairs = MK.Menu(settings[9,2];options=[("Pair 1",1),("Pair 2",2),("Pair 3",3)])
    update = MK.Button(settings[10,1:2];label="Update comparison")
    status = MK.Label(settings[11,1:2],"")
    function draw()
        value(key,scale) = scale*parse(Float64,fields[key].stored_string[])
        try
            m = model(;waist=value(:waist,1e-6),separation=value(:separation,1e-6),
                      power=value(:power,1e-3),wavelength=value(:wavelength,1e-9))
            fig,_ = panel(m;plane=planes.selection[],metric=metrics.selection[],
                           manifold=manifolds.selection[],pair=pairs.selection[])
            show_plot(fig)
            status.text[] = ""
        catch error
            status.text[] = sprint(showerror,error)
            @warn "Could not render comparison" exception=(error,catch_backtrace())
        end
    end
    MK.on(_->draw(),update.clicks)
    draw()
    return settings
end

end

if abspath(PROGRAM_FILE)==(@__FILE__)
    if !isempty(ARGS) && first(ARGS)=="--compare-scattering"
        V = OOTDisplacedVisualizer
        scale = length(ARGS)>1 ? parse(Float64,ARGS[2]) : 1.
        name = scale==1 ? "displaced_angled_scattering_comparison.png" :
            "displaced_angled_scattering_comparison_$(scale)x_log.png"
        path = joinpath(@__DIR__,"figures",name)
        mkpath(dirname(path))
        V.MK.save(path,V.scattering_comparison(;displaced_power_scale=scale,log_force=scale!=1);px_per_unit=3)
    elseif !isempty(ARGS) && first(ARGS)=="--combined"
        V = OOTDisplacedVisualizer
        waist_um = length(ARGS)>1 ? parse(Float64,ARGS[2]) : 200.
        name = waist_um==200 ? "combined_scattering_force_500um.png" :
            "combined_scattering_force_500um_angled_$(string(round(Int,waist_um)))um.png"
        path = joinpath(@__DIR__,"figures",name)
        mkpath(dirname(path))
        V.MK.save(path,V.combined_scattering_figure(;angled_waist=1e-6waist_um);px_per_unit=4)
    elseif !isempty(ARGS) && first(ARGS)=="--scattering"
        V = OOTDisplacedVisualizer
        path = length(ARGS)>1 ? ARGS[2] : joinpath(@__DIR__,"figures","displaced_scattering_force.png")
        mkpath(dirname(path))
        V.MK.save(path,V.scattering_figure();px_per_unit=4)
    elseif ARGS==["--check"]
        OOTDisplacedVisualizer.validate()
    elseif !isempty(ARGS) && first(ARGS)=="--export"
        using .OOTDisplacedVisualizer
        f,d = OOTDisplacedVisualizer.panel(OOTDisplacedVisualizer.model())
        path = length(ARGS)>1 ? ARGS[2] : joinpath(@__DIR__,"figures","displaced_auxiliary_comparison.png")
        mkpath(dirname(path))
        OOTDisplacedVisualizer.MK.save(path,f;px_per_unit=2)
        for (name,row) in zip(("Displaced","Angled"),d)
            println(name,": ",row)
        end
    else
        import GLMakie
        GLMakie.activate!()
        plot_screen = GLMakie.Screen(;title="Displaced-beam OOT comparison")
        settings = OOTDisplacedVisualizer.viewer(fig->display(plot_screen,fig))
        settings_screen = display(GLMakie.Screen(;title="Displaced-beam OOT controls"),settings)
        isinteractive() || wait(settings_screen)
    end
end
