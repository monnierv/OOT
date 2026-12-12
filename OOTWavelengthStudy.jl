# Included by OOT2DVisualizer.
function wavelength_sources(sources, wavelength)
    (map(p -> BeamPair(; wavelength,p.powers,p.waists,p.half_angle,p.phase,p.center,
                        p.orientation,p.p_forward,p.matched), sources[1:2])...,
     NormalBeamPair(; wavelength,sources[3].beam.powers,sources[3].beam.waists,
                      phase=sources[3].beam.phase))
end

function wavelength_field(pairs, alphas, g, e, r)
    point = evaluate(pairs,g,e,r...;pair_responses=alphas)
    return point.ground,point.excited
end

field_gradient(f) = hcat(collect.((f.field_gradx,f.field_grady,f.field_gradz))...)

function wavelength_config(sources,g,e,cooling,y_half_angle,wavelength_nm,target,bare_hz)
    nominal = transverse_pairs(wavelength_sources(sources,wavelength_nm*1e-9); y_half_angle)
    alphas = auxiliary_alpha(nominal)
    origin = (0.,0.,0.)
    _, field = wavelength_field(nominal,alphas,g,e,origin)
    factor = target/norm(field_gradient(field))
    pairs = map(p->rebuild_pair(p;powers=factor .* p.beam.powers),nominal)
    _, field = wavelength_field(pairs,alphas,g,e,origin)
    G = field_gradient(field)
    R = hcat([collect(axis ./ norm(axis)) for axis in COOLING_AXES_3D]...)
    reference_layout = oblique_cooling(pairs,g,e,cooling).layout
    layout = ntuple(3) do i
        p = reference_layout[i]
        axis = R[:,i]
        helicity = e.gF * dot(axis,G*axis)<0 ? -1 : 1
        CoolingPair(;p.orientation,p.along_y,helicity,p.intensity,p.waist,detuning=2π*bare_hz)
    end
    return (; pairs,alphas,g,e,R,layout,G,bare_hz,wavelength_nm)
end

function wavelength_optics(config,r)
    scale = -1/(2C0*OOTPhysics.EPS0*OOTPhysics.HPLANCK)
    scalar = 0.
    tensor = zeros(ComplexF64,4,4)
    for (pair,alpha) in zip(config.pairs,config.alphas)
        intensity = OOTPhysics.pair_spin(pair,r...).intensity
        scalar += scale*intensity*(alpha[2].scalar-alpha[1].scalar)
        E = optical_pair_field(pair,r)
        tensor .+= tensor_hz(real(E*E')-intensity/3*I,alpha[2].tensor)
    end
    return scalar, opnorm(Hermitian(tensor))
end

function wavelength_response(config,r;losses=false)
    _, excited = wavelength_field(config.pairs,config.alphas,config.g,config.e,r)
    scalar, tensor = wavelength_optics(config,r)
    center = config.bare_hz-scalar
    local_layout = map(config.layout) do p
        CoolingPair(; p.orientation,p.along_y,p.helicity,p.intensity,p.waist,detuning=2π*center)
    end
    response = cooling_response((;position=r,excited),config.e,ObliqueCooling(config.R,local_layout))
    B = collect(excited.field)
    offsets = (config.e.gF*OOTPhysics.MU_B/OOTPhysics.HPLANCK) .* (config.R' * B)
    lines = [center + direction*offsets[i] for i in 1:3 for direction in (-1,1)]
    weights = map(1:3) do i
        axial = config.R[:,i]
        power = local_layout[i].intensity * OOTPhysics.cooling_envelope(
            sum(abs2,collect(r)-dot(axial,r)*axial),local_layout[i].waist)
        sum(OOTPhysics.detuned_saturation(2π*lines[j],power/OOTPhysics.COOLING_SATURATION_INTENSITY,
            OOTPhysics.COOLING_LINEWIDTH) for j in (2i-1,2i))
    end
    occupation = sum(weights)/(2*(1+sum(weights)))
    aux = losses ? real(tr(auxiliary_scattering_operator(AUXILIARY_LINE_MODEL,config.pairs,r)))/4 : NaN
    dark = losses ? real(tr(auxiliary_scattering_operator(AUXILIARY_LINE_MODEL,config.pairs,r;weight=dark_branching)))/4 : NaN
    return (;response,center,lines,tensor,occupation,aux,loss_rate=dark*occupation)
end

# Bound the detuning over the entire box. The squared distance from a beam
# axis and the absolute axial displacement reach their maxima at vertices.
function wavelength_box_bound(config,edges)
    vertices = [OOTPhysics.grating_position(config.pairs,r) for r in Iterators.product(edges...)]
    lower_shift = 0.
    vector_bound = zeros(3)
    tensor_bound = 0.
    scale = 1/(2C0*OOTPhysics.EPS0*OOTPhysics.HPLANCK)
    for (pair,alpha) in zip(config.pairs,config.alphas)
        beam = pair.beam
        (directions,polarizations) = OOTPhysics.beam_geometry(pair)
        peak = 2 .* beam.powers ./ (π .* beam.waists.^2)
        envelopes = ntuple(2) do i
            k = directions[i]
            rayleigh = π*beam.waists[i]^2/beam.wavelength
            offsets = [r .- pair.center for r in vertices]
            axial = maximum(r->abs(dot(k,r)),offsets)
            radial2 = maximum(r->sum(abs2,r .- dot(k,r).*k),offsets)
            width_factor = 1+(axial/rayleigh)^2
            midpoint = OOTPhysics.grating_position(config.pairs,map(edge->sum(edge)/2,edges)) .- pair.center
            half_diagonal = norm(map(edge->(edge[2]-edge[1])/2,edges))
            near_radius = max(0.,norm(midpoint .- dot(k,midpoint).*k)-half_diagonal)
            low = peak[i]*exp(-2radial2/beam.waists[i]^2)/width_factor
            high = peak[i]*exp(-2near_radius^2/(beam.waists[i]^2*width_factor))
            (;low,high)
        end
        lower = map(v->v.low,envelopes)
        upper = map(v->v.high,envelopes)
        coeff = -scale*(alpha[2].scalar-alpha[1].scalar)
        lower_shift += coeff*(coeff>=0 ? sum(lower) : sum(upper))
        spin = collect(OOTPhysics.cross3(polarizations...))
        q = (2π/beam.wavelength) .* (directions[1] .- directions[2])
        phase_lo,phase_hi = extrema(dot(q,r .- pair.center)+beam.phase for r in vertices)
        max_sine = ceil((phase_lo-π/2)/π) <= floor((phase_hi-π/2)/π) ?
                   1. : max(abs(sin(phase_lo)),abs(sin(phase_hi)))
        vector_bound .+= scale*abs(alpha[2].vector)/config.e.F*sqrt(prod(upper))*max_sine .*
                         abs.(config.R' * spin)
        # For fully linearly polarized light the F=3/2 tensor factor has
        # operator norm one. An incoherent sum of linear polarizations obeys
        # the same bound by convexity, including elliptic pair polarization.
        tensor_bound += scale*abs(alpha[2].tensor)*sum(upper)
    end
    return (; scalar=config.bare_hz-lower_shift,
              vector=config.bare_hz-lower_shift+maximum(vector_bound),
              tensor=config.bare_hz-lower_shift+maximum(vector_bound)+tensor_bound)
end

function wavelength_red_bound(config,widths)
    edges = map(widths) do w
        edges = range(-w,w;length=17)
        collect(zip(edges[1:end-1],edges[2:end]))
    end
    bounds = [wavelength_box_bound(config,box) for box in Iterators.product(edges...)]
    return (; scalar=maximum(x->x.scalar,bounds),vector=maximum(x->x.vector,bounds),
              tensor=maximum(x->x.tensor,bounds))
end

function wavelength_metrics(config; nodes=25)
    origin = (0.,0.,0.)
    center = wavelength_response(config,origin;losses=true)
    widths = central_noise_widths(config.pairs)
    h = 1e-8
    J = hcat(map(1:3) do axis
        delta = ntuple(i->i==axis ? h : 0.,3)
        collect(wavelength_response(config,delta).response.force .-
                wavelength_response(config,.-delta).response.force) ./ (2h)
    end...)
    damping = -center.response.velocity_jacobian
    K = -(J+J')/2
    dynamics = [zeros(3,3) Matrix{Float64}(I,3,3); J/YB171_MASS -damping/YB171_MASS]
    coordinates = map(w->range(-w,w;length=nodes),widths)
    grid = [wavelength_response(config,OOTPhysics.grating_position(config.pairs,r);losses=true) for r in Iterators.product(coordinates...)]
    work = ntuple(3) do axis
        xs = range(0.,widths[axis];length=301)
        direction = OOTPhysics.grating_position(config.pairs,ntuple(i->Float64(i==axis),3))
        fs = [dot(wavelength_response(config,x.*direction).response.force,direction) for x in xs]
        # Integrate only through the first restoring segment from the origin.
        crossing = findfirst(>=(0),fs[2:end])
        last_index = isnothing(crossing) ? length(xs) : crossing+1
        -sum((fs[i]+fs[i+1])*step(xs)/2 for i in 1:last_index-1)/OOTPhysics.KB*1e6
    end
    return (; center,K,damping,red_bound=wavelength_red_bound(config,widths),growth=maximum(real,eigvals(dynamics)),work,
        detuning=extrema(x.center for x in grid),
        beam_detunings=(minimum(x->minimum(x.lines),grid),maximum(x->maximum(x.lines),grid)),
        upper_with_tensor=maximum(x->maximum(x.lines)+x.tensor,grid),
        force=maximum(x->norm(x.response.force),grid),
        aux=extrema(x.aux for x in grid),loss=extrema(x.loss_rate for x in grid))
end

function plot_wavelength_study(; sources=DEFAULT_PAIRS, g=DEFAULT_GROUND,e=DEFAULT_EXCITED,
                                cooling=DEFAULT_COOLING,y_half_angle=0.01,bare_hz=120e3)
    reference = transverse_comparison(wavelength_sources(sources,1479.7e-9),g,e,cooling;y_half_angle)
    matched = last(reference.pair_sets)
    target = norm(field_gradient(evaluate(matched,g,e,0.,0.,0.).excited))
    configs = map((1478.9,1478.7)) do nm
        wavelength_config(sources,g,e,cooling,y_half_angle,nm,target,bare_hz)
    end
    metrics = map(wavelength_metrics,configs)
    fig = Figure(size=(1060,920))
    for (column,(config,m)) in enumerate(zip(configs,metrics))
        wx,_,wz = central_noise_widths(config.pairs)
        x,z = range(-wx,wx;length=81),range(-wz,wz;length=81)
        data = [wavelength_response(config,(u,0.,v);losses=true) for u in x,v in z]
        plots = (([p.center/1e3 for p in data],"Scalar-corrected detuning (kHz)"),
                 ([maximum(p.lines)/1e3 for p in data],"Bluest cooling beam (kHz)"),
                 ([norm(p.response.force)*1e24 for p in data],"Scattering force (10⁻²⁴ N)"),
                 ([p.loss_rate for p in data],"Shelving hazard (s⁻¹)"))
        for (row,(values,label)) in enumerate(plots)
            ax = Axis(fig[row,2column-1];title=row==1 ? "$(config.wavelength_nm) nm" : "",
                      xlabel=row==4 ? "x (µm)" : "",ylabel="z (µm)",aspect=DataAspect())
            hm = heatmap!(ax,x.*1e6,z.*1e6,values)
            Colorbar(fig[row,2column],hm;label)
            if row==3
                ids = 1:8:length(x)
                peak = maximum(values)
                scale = 4/max(peak,eps())
                arrows2d!(ax,[Point2f(1e6x[i],1e6z[j]) for i in ids for j in ids],
                    [Vec2f(1e24*scale*data[i,j].response.force[1],1e24*scale*data[i,j].response.force[3])
                     for i in ids for j in ids]; color=:white)
            end
        end
        base_alpha = map(model->PolarizabilityExplorer.polarizabilities(model,config.wavelength_nm),
                         PHYSICAL_POLARIZABILITIES)
        @show config.wavelength_nm base_alpha config.G sum(sum(p.beam.powers) for p in config.pairs)
        @show map(p->p.helicity,config.layout) m
    end
    return (;fig,configs,metrics,target)
end

