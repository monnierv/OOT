# Included only in the 2D visualizer.
using ..OOTPhysics: transverse_pairs, COOLING_AXES_3D
const PHYSICAL_POLARIZABILITIES = (PolarizabilityExplorer.polarizability_model(1,1),
                                  PolarizabilityExplorer.polarizability_model(3,3))

auxiliary_beam(p::BeamPair) = p
auxiliary_beam(p) = p.beam
const LAB_SPHERICAL = (ComplexF64[1,-im,0]/sqrt(2),ComplexF64[0,0,1],ComplexF64[-1,-im,0]/sqrt(2))
include("OOTAuxiliaryLoss.jl")
const AUXILIARY_LINE_MODEL = auxiliary_loss_model()
const VIZ_SPIN = let up = diagm(1=>sqrt.([3.,4.,3.]))
    (complex.((up+up')/2),(up-up')/(2im),complex.(diagm([1.5,0.5,-0.5,-1.5])))
end
const VIZ_QUADRUPOLES = [(a*b+b*a)/2 for a in VIZ_SPIN,b in VIZ_SPIN]

function rebuild_pair(p;phase=p.beam.phase,powers=p.beam.powers)
    beam = p.beam
    next = BeamPair(;beam.wavelength,powers,beam.waists,beam.half_angle,phase)
    return OOTPhysics.MirroredBeamPair(next,p.grating,p.propagation,p.center)
end

function transverse_offsets(pairs,offsets,mismatches)
    return map(pairs) do p
        axis = findfirst(!iszero,p.grating)
        phase = p.beam.phase+2π*1e-9*offsets[axis]/p.beam.wavelength
        p1,p2 = p.beam.powers
        # Transfer power within a pair, preserving its total irradiance budget.
        imbalance = mismatches[axis]*min(p1,p2)
        rebuild_pair(p;phase,powers=(p1+imbalance,p2-imbalance))
    end
end

function transverse_snapshot(pairs,noise,offsets,mismatches)
    common = noise.enabled ? noise.common_offset+noise.common_amplitude*sin(2π*noise.frequency*noise.time) : 0.
    translated = ntuple(i->offsets[i]+(noise.axis in (0,i) ? common : 0.),3)
    return transverse_offsets(pairs,translated,mismatches)
end

struct ObliqueCooling{L}
    rotation::Matrix{Float64}
    layout::L
end
Base.iterate(c::ObliqueCooling,args...) = iterate(c.layout,args...)

function oblique_cooling(pairs,g,e,cooling)
    R = hcat([collect(a ./ norm(a)) for a in COOLING_AXES_3D]...)
    field = evaluate(pairs,g,e,0.,0.,0.).excited
    G = hcat(collect.((field.field_gradx,field.field_grady,field.field_gradz))...)
    source = (cooling[1],cooling[2],length(cooling)==3 ? cooling[3] : CoolingPair())
    layout = ntuple(3) do i
        a = R[:,i]
        helicity = e.gF * dot(a,G*a) < 0 ? -1 : 1
        p = source[i]
        CoolingPair(;orientation=i==3 ? π/2 : 0.,along_y=i==2,helicity,p.detuning,p.intensity,p.waist)
    end
    return ObliqueCooling(R,layout)
end

function OOTPhysics.cooling_response(sample,e,cooling::ObliqueCooling,velocity=(0.,0.,0.))
    R = cooling.rotation
    f = sample.excited
    G = R' * hcat(collect.((f.field_gradx,f.field_grady,f.field_gradz))...) * R
    local_field = (;field=Tuple(R'*collect(f.field)),field_gradx=Tuple(G[:,1]),
                    field_grady=Tuple(G[:,2]),field_gradz=Tuple(G[:,3]))
    result = cooling_response((;excited=local_field,position=Tuple(R'*collect(sample.position))),
                              e,cooling.layout,Tuple(R'*collect(velocity)))
    return (;force=Tuple(R*collect(result.force)),position_jacobian=R*result.position_jacobian*R',
            velocity_jacobian=R*result.velocity_jacobian*R')
end

function optical_pair_field(pair,r)
    b = pair.beam
    offset = r .- pair.center
    (k1,k2),(e1,e2) = OOTPhysics.beam_geometry(pair)
    i1 = first(OOTPhysics.gaussian_at(b,1,k1,offset))
    i2 = first(OOTPhysics.gaussian_at(b,2,k2,offset))
    phase = (2π/b.wavelength)*dot(k1.-k2,offset)+b.phase
    return collect(sqrt(i1).*e1 .+ (sqrt(i2)*cis(-phase)).*e2)
end

auxiliary_alpha(pairs) = map(pairs) do p
    map(model->PolarizabilityExplorer.polarizabilities(model,p.beam.wavelength*1e9),
        PHYSICAL_POLARIZABILITIES)
end

function tensor_hz(Q,alpha)
    return -alpha/(2C0*OOTPhysics.EPS0*OOTPhysics.HPLANCK) *
           sum(Q[i,j]*VIZ_QUADRUPOLES[i,j] for i in 1:3,j in 1:3)
end

function stark_diagnostics(pairs,alpha,r)
    scalar = zeros(2)
    tensor = zeros(ComplexF64,4,4)
    scale = -1/(2C0*OOTPhysics.EPS0*OOTPhysics.HPLANCK)
    for (p,a) in zip(pairs,alpha)
        E = optical_pair_field(p,r)
        intensity = sum(abs2,E)
        scalar .+= scale*intensity .* (a[1].scalar,a[2].scalar)
        tensor .+= tensor_hz(real(E*E')-intensity/3*I,a[2].tensor)
    end
    R = auxiliary_scattering_operator(AUXILIARY_LINE_MODEL,pairs,r)
    return (; scalar=Tuple(scalar), differential=scalar[2]-scalar[1],
            tensor=opnorm(Hermitian(tensor)),tensor_offdiag=maximum(abs,tensor-Diagonal(tensor)),
            scattering=real(tr(R))/4, scattering_max=eigmax(R))
end

# Estimate each omitted beat harmonic in Hz using the mean optical response
# at its two frequencies. Report twice the norm of its positive-frequency
# coefficient as an upper bound on its instantaneous Hamiltonian.
function beat_bounds(pairs,alpha,r,e)
    fields = map(p->optical_pair_field(p,r),pairs)
    scale = -1/(2C0*OOTPhysics.EPS0*OOTPhysics.HPLANCK)
    return [begin
        E,F = fields[i],fields[j]
        coherence = E*F'
        sym = (coherence+transpose(coherence))/2
        Q = sym-tr(sym)/3*I
        spin = im .* (coherence[3,2]-coherence[2,3],
                      coherence[1,3]-coherence[3,1],coherence[2,1]-coherence[1,2])
        g_pair = (alpha[i][1].scalar+alpha[j][1].scalar)/2
        e_pair = map((x,y)->(x+y)/2,alpha[i][2],alpha[j][2])
        scalar = scale*(e_pair.scalar-g_pair)*tr(coherence)
        vector = scale*e.alpha_v/(2e.F)*sum(spin[k]*VIZ_SPIN[k] for k in 1:3)
        tensor = tensor_hz(Q,e_pair.tensor)
        beat = abs(C0/pairs[i].beam.wavelength-C0/pairs[j].beam.wavelength)
        (; beat,scalar=2abs(scalar),vector=2opnorm(vector),tensor=2opnorm(tensor),
           total=2opnorm(scalar*I+vector+tensor))
    end for i in 1:length(pairs)-1 for j in i+1:length(pairs)]
end

function transverse_response(pairs,g,e,layout,r=(0.,0.,0.))
    point = evaluate(pairs,g,e,r...)
    response = cooling_response(point,e,layout)
    K = -(response.position_jacobian+response.position_jacobian')/2
    damping = -response.velocity_jacobian
    return (;point,K,damping,weakest=eigmin(Symmetric(K)),response)
end

function transverse_comparison(sources,g,e,cooling;y_half_angle=0.01)
    mirror = mirrored_pairs(sources;y_half_angle)
    transverse = transverse_pairs(sources;y_half_angle)
    m_layout = (cartesian_cooling(cooling[1:2])...,
                length(cooling)==3 ? cooling[3] : CoolingPair(along_y=true))
    t_layout = oblique_cooling(transverse,g,e,cooling)
    m = path_equilibrium(mirror,g,e,m_layout)
    t = path_equilibrium(transverse,g,e,t_layout)
    m.stable && t.stable && m.stiffness>0 && t.stiffness>0 ||
        throw(ArgumentError("stiffness matching needs two stable central sites"))
    # A zero-force site stays at the same position when the entire field is
    # scaled in this projected-vector model. Its stiffness scales linearly.
    factor = m.stiffness/t.stiffness
    matched = map(p->rebuild_pair(p;powers=factor .* p.beam.powers),transverse)
    return (; pair_sets=(mirror,transverse,matched), layouts=(m_layout,t_layout,t_layout),factor)
end

function robustness_rows(comparison,g,e)
    rows = NamedTuple[]
    for (geometry,pairs,cooling) in zip((:mirrored,:transverse,:matched),
                                        comparison.pair_sets,comparison.layouts)
        ideal = path_equilibrium(pairs,g,e,cooling)
        widths = collect(central_noise_widths(pairs))
        for (mode,levels) in ((:path,PATH_AMPLITUDES_NM),(:power,(0.,.01,.05,.10,.25,.50)))
            for amount in levels
                checks = map(((1.,0.,0.),(0.,1.,0.),(0.,0.,1.),
                              (1.,1.,1.),(1.,1.,-1.),(1.,-1.,1.),(-1.,1.,1.),
                              (-1.,-1.,-1.),(-1.,0.,0.),(0.,-1.,0.),(0.,0.,-1.))) do pattern
                    offsets = amount .* pattern
                    altered = if geometry===:mirrored
                        map(pairs) do p
                            i = findfirst(!iszero,p.grating)
                            if mode===:path
                                delta = sum(p.propagation)>0 ? 2π*1e-9*offsets[i]/p.beam.wavelength : 0.
                                rebuild_pair(p;phase=p.beam.phase+delta)
                            else
                                rebuild_pair(p;powers=p.beam.powers .* (1+sum(p.propagation)*offsets[i]))
                            end
                        end
                    else
                        zeroes = (0.,0.,0.)
                        transverse_offsets(pairs,mode===:path ? offsets : zeroes,mode===:power ? offsets : zeroes)
                    end
                    central_noise_equilibrium(altered,g,e,cooling,ideal,widths)
                end
                stable = filter(r->r.stable,checks)
                push!(rows,(;geometry,mode,amount,stable=length(stable)/length(checks),
                    displacement=isempty(stable) ? NaN : maximum(r->norm(r.position-ideal.position),stable),
                    stiffness=isempty(stable) ? NaN : minimum(r->r.stiffness/ideal.stiffness,stable)))
            end
        end
    end
    return rows
end

function plot_transverse_comparison(comparison,g,e; levels=41, show_sites=true)
    fig = Figure(size=(1500,1260))
    labels = ("Mirrored","Transverse · equal power","Transverse · equal weakest stiffness")
    titles = ("|Bₑ| (µT)","|Fₛ꜀| (10⁻²⁴ N)","Δ scalar shift (kHz)","Tensor norm (kHz)","Auxiliary scattering (s⁻¹)","‖∇Bₑ‖ (T/m)")
    summaries = NamedTuple[]
    width_x, _, width_z = central_noise_widths(first(comparison.pair_sets))
    xs = range(-width_x*1e6,width_x*1e6;length=levels)
    zs = range(-width_z*1e6,width_z*1e6;length=levels)
    grid = [(x*1e-6,0.,z*1e-6) for x in xs,z in zs]
    arrow_scale = 0.08*min(width_x,width_z)*1e6
    panels = map(comparison.pair_sets,comparison.layouts) do pairs,layout
        alpha = auxiliary_alpha(pairs)
        points = map(r->evaluate(pairs,g,e,r...),grid)
        field = map(p->p.excited.field,points)
        gradient = map(points) do p
            f = p.excited
            sqrt(sum(sum(abs2,column) for column in (f.field_gradx,f.field_grady,f.field_gradz)))
        end
        forces = map(p->cooling_response(p,e,layout).force,points)
        shifts = map(r->stark_diagnostics(pairs,alpha,r),grid)
        eq = path_equilibrium(pairs,g,e,layout)
        push!(summaries,(;equilibrium=eq,center=transverse_response(pairs,g,e,layout),
                          diagnostic=stark_diagnostics(pairs,alpha,(0.,0.,0.)),alpha))
        return (1e6.*norm.(field),1e24.*norm.(forces),map(r->r.differential/1000,shifts),
                map(r->r.tensor/1000,shifts),map(r->r.scattering,shifts),gradient),field,forces
    end
    for row in 1:6
        peak = maximum(p->maximum(abs,p[1][row]),panels)
        peak = iszero(peak) ? 1. : peak
        for (column,panel) in enumerate(panels)
            ax = Axis(fig[row,column];title=row==1 ? labels[column] : "",
                      xlabel=row==6 ? "x (µm)" : "",ylabel="z (µm)",aspect=DataAspect())
            hm = heatmap!(ax,xs,zs,panel[1][row];colorrange=(row==3 ? -peak : 0.,peak),
                          colormap=row==3 ? :balance : :viridis)
            if row in (1,2)
                vectors = panel[row+1]
                max_vector = maximum(norm,vectors)
                ids = arrow_indices(xs,13)
                arrows2d!(ax,[Point2f(xs[i],zs[j]) for i in ids for j in ids],
                    [Vec2f(((vectors[i,j][1],vectors[i,j][3]).*(arrow_scale/(iszero(max_vector) ? 1.0 : max_vector)))...) for i in ids for j in ids];
                    color=:white,tipwidth=5,tiplength=4)
                r = summaries[column].equilibrium
                all(isfinite,r.position) && scatter!(ax,[Point2f(1e6r.position[1],1e6r.position[3])];
                                                     color=:orange,marker=:diamond,markersize=8,visible=show_sites)
            end
            column==3 && Colorbar(fig[row,4],hm;label=titles[row])
        end
    end
    return (;fig,summaries)
end

function plot_transverse_robustness(rows)
    fig = Figure(size=(1100,720))
    for (column,mode) in enumerate((:path,:power)), (row,metric) in enumerate((:stable,:displacement,:stiffness))
        ax = Axis(fig[row,column];xlabel=mode===:path ? "Path offset (nm)" : "Power mismatch (%)",
                  ylabel=("Stable cases (%)","Largest stable displacement (µm)","Minimum stiffness / ideal")[row])
        for (geometry,label) in ((:mirrored,"Mirrored"),(:transverse,"Transverse equal power"),(:matched,"Transverse matched stiffness"))
            data = filter(r->r.geometry===geometry && r.mode===mode,rows)
            scale = (100,1e6,1)[row]
            scatterlines!(ax,[r.amount*(mode===:path ? 1 : 100) for r in data],
                          [scale*getproperty(r,metric) for r in data];label)
        end
        row==1 && column==1 && axislegend(ax;position=:lb)
    end
    return fig
end

function report_transverse_comparison(comparison,summaries,e)
    labels = ("Mirrored","Transverse at equal power","Transverse at matched stiffness")
    for (label,pairs,layout,summary) in zip(labels,comparison.pair_sets,comparison.layouts,summaries)
        println("\n",label)
        field = summary.center.point.excited
        gradient = hcat(collect.((field.field_gradx,field.field_grady,field.field_gradz))...)
        println("Central excited fictitious-field gradient (T/m)")
        display(gradient)
        println("Central scattering stiffness (N/m) and damping (kg/s)")
        display(summary.center.K)
        display(summary.center.damping)
        println("Local dynamical equilibrium (m), stiffness (N/m), growth rate (s⁻¹)")
        println(summary.equilibrium)
        println("Central scalar and tensor shifts (Hz), auxiliary scattering rates (s⁻¹)")
        println(summary.diagnostic)
        detunings = [p.detuning/(2π)-summary.diagnostic.differential
                     for p in (layout isa ObliqueCooling ? layout.layout : layout)]
        println("Central detunings after adding the differential scalar shift alone (Hz)")
        println(detunings)
        if length(pairs)==3
            println("Central differential Stark beat bounds and beat frequencies (Hz)")
            foreach(println,beat_bounds(pairs,summary.alpha,(0.,0.,0.),e))
        end
    end
    println("Scattering stiffness and damping use the projected vector shifts. Scalar and tensor shifts are displayed separately.")
end
