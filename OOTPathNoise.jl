# Included by OOT2DVisualizer. All path lengths are differential paths within
# each coherent pair. A single laser phase common to both beams cancels.
const PATH_AMPLITUDES_NM = (0.,0.1,0.5,1.,5.,10.,25.,50.,100.)
const PATH_FREQUENCIES_HZ = (1.,10.,60.,100.,500.,1000.)

struct PathNoise
    enabled::Bool
    axis::Int
    common_offset::Float64
    mismatch_offset::Float64
    common_amplitude::Float64
    mismatch_amplitude::Float64
    frequency::Float64
    time::Float64
    phase::Float64
end
PathNoise() = PathNoise(false,0,0.,0.,0.,0.,60.,0.,0.)

function shifted_paths(pairs, common_nm, mismatch_nm, axis=0)
    map(pairs) do pair
        pair isa OOTPhysics.MirroredBeamPair || return pair
        axis != 0 && OOTPhysics.grating_index(pair)!=axis && return pair
        beam = pair.beam
        # The mismatch is the difference between the two mirrored gratings.
        # Split it symmetrically, so its mean cannot translate the grating.
        side = sum(OOTPhysics.grating_components(pairs,pair.propagation))
        phase = beam.phase + (2π*1e-9/beam.wavelength)*(common_nm + side*mismatch_nm/2)
        shifted = BeamPair(; beam.wavelength,beam.powers,beam.waists,beam.half_angle,phase, beam.center, beam.orientation, beam.p_forward, beam.matched)
        OOTPhysics.MirroredBeamPair(shifted,pair.grating,pair.propagation,pair.center)
    end
end

function shifted_paths(pairs,noise::PathNoise)
    noise.enabled || return pairs
    angle = 2π*noise.frequency*noise.time
    return shifted_paths(pairs,noise.common_offset+noise.common_amplitude*sin(angle),
                         noise.mismatch_offset+noise.mismatch_amplitude*sin(angle+noise.phase),noise.axis)
end

function residual_spin(pairs,x,y,z)
    # Each adjacent mirror pair shares a grating axis. Project each group's
    # vector before taking the combined RMS, so an unwanted contribution
    # parallel to a different group's desired axis remains visible.
    square = 0.
    for i in 1:2:length(pairs)
        p,q = pairs[i],pairs[i+1]
        spin = OOTPhysics.pair_spin(p,x,y,z).spin .+ OOTPhysics.pair_spin(q,x,y,z).spin
        transverse = spin .- dot(spin,p.grating).*p.grating
        square += sum(abs2,transverse)
    end
    return sqrt(square)
end

function spin_to_field(state)
    return abs(state.alpha_v/(2C0*OOTPhysics.EPS0*OOTPhysics.MU_B*state.gF*state.F))
end

function path_equilibrium(pairs,g,e,cooling; guess=nothing, mass=YB171_MASS)
    indices = any(p->p.along_y,cooling) ? (1,2,3) : (1,3)
    n = length(indices)
    x = isnothing(guess) ? zeros(n) : copy(guess)
    function response(u)
        r = ntuple(i->i in indices ? u[findfirst(==(i),indices)] : 0.,3)
        cooling_response(evaluate(pairs,g,e,r...),e,cooling)
    end
    for _ in 1:30
        r = response(x)
        J = r.position_jacobian
        sv = svdvals(J)
        sv[end]>1e-9*sv[1] || break
        step = J \ collect(r.force)
        if norm(step)<1e-13
            damping = r.velocity_jacobian
            K = -(J+J')/2
            dynamics = [zeros(n,n) Matrix{Float64}(I,n,n); J/mass damping/mass]
            growth = maximum(real,eigvals(dynamics))
            return (; position=x, stiffness=eigmin(Symmetric(K)), growth, stable=growth<0)
        end
        x .-= step * min(1.,20e-6/norm(step))
    end
    return (; position=fill(NaN,n),stiffness=NaN,growth=NaN,stable=false)
end

function central_noise_widths(pairs)
    return ntuple(3) do i
        k = findfirst(p->OOTPhysics.grating_index(p)==i,pairs)
        isnothing(k) && return 0.
        beam = pairs[k].beam
        iszero(beam.half_angle) ? 0. : beam.wavelength/(4sin(beam.half_angle))
    end
end

function central_noise_points(pairs,is3d)
    widths = central_noise_widths(pairs)
    axis(i) = widths[i] == 0 || (!is3d && i==2) ? (0.,) :
              range(-widths[i],widths[i];length=is3d ? 11 : 23)
    return (OOTPhysics.grating_position(pairs,u) for u in Iterators.product(axis(1),axis(2),axis(3)))
end

function central_noise_equilibrium(pairs,g,e,cooling,baseline,widths)
    origin = baseline.position
    within(eq) = all(isfinite,eq.position) && all(abs.(length(origin)==3 ? OOTPhysics.grating_components(pairs,eq.position-origin) : eq.position-origin) .<= widths .+ 1e-12)
    primary = path_equilibrium(pairs,g,e,cooling;guess=origin)
    within(primary) && primary.stable && return primary
    fallback = within(primary) ? primary : (; position=fill(NaN,length(origin)),
                                             stiffness=NaN,growth=NaN,stable=false)
    # If Newton from the ideal site misses an equilibrium, try neighboring
    # starting points within the same cell. This is a finite search.
    for seed in Iterators.product(((-0.75w,0.,0.75w) for w in widths)...)
        all(iszero,seed) && continue
        root = path_equilibrium(pairs,g,e,cooling;guess=origin .+ collect(length(origin)==3 ? OOTPhysics.grating_position(pairs,seed) : seed))
        within(root) || continue
        root.stable && return root
        all(isfinite,fallback.position) || (fallback=root)
    end
    return fallback
end

function path_noise_sweep(pairs,g,e,cooling;axis=0)
    is3d = any(p->p.along_y,cooling)
    points = central_noise_points(pairs,is3d)
    baseline = path_equilibrium(pairs,g,e,cooling)
    baseline.stable || throw(ArgumentError("the noiseless origin-near equilibrium is not stable"))
    widths = collect(central_noise_widths(pairs))[is3d ? [1,2,3] : [1,3]]
    scale = spin_to_field(e)
    reference = maximum(r->norm(evaluate(pairs,g,e,r...).excited.field),points)
    result = NamedTuple[]
    phases = range(0,2π;length=33)[1:end-1]
    for mode in (:common,:mismatch), amplitude in PATH_AMPLITUDES_NM
        # Include exact positive/negative extrema. Frequency changes the
        # time parametrization, not this instantaneous force calculation.
        function at_phase(phase)
            offset = amplitude*sin(phase)
            shifted = shifted_paths(pairs,mode===:common ? offset : 0.,
                                    mode===:mismatch ? offset : 0.,axis)
            eq = central_noise_equilibrium(shifted,g,e,cooling,baseline,widths)
            return shifted,eq
        end
        snapshots = map(phases) do phase
            p,eq = at_phase(phase)
            residual = scale*maximum(r->residual_spin(p,r...),points)
            (; displacement=norm(eq.position-baseline.position),eq.stiffness,eq.growth,
               eq.stable,residual)
        end
        # Refine each bracketed stability boundary so a narrow stable
        # window near a zero crossing is not counted as a whole sample bin.
        stable_phase = 0.
        stable_snapshots = filter(s->s.stable,snapshots)
        for i in eachindex(phases)
            j = mod1(i+1,length(phases))
            a,b = phases[i],j==1 ? 2π : phases[j]
            first_stable, last_stable = snapshots[i].stable,snapshots[j].stable
            if first_stable == last_stable
                first_stable && (stable_phase += b-a)
                continue
            end
            lo,hi = a,b
            for _ in 1:16
                mid = (lo+hi)/2
                stable = last(at_phase(mid)).stable
                if stable == first_stable
                    lo = mid
                else
                    hi = mid
                end
            end
            boundary = (lo+hi)/2
            stable_phase += first_stable ? boundary-a : b-boundary
            edge = last(at_phase(first_stable ? lo : hi))
            push!(stable_snapshots,(; displacement=norm(edge.position-baseline.position),
                                     edge.stiffness,edge.growth,edge.stable,residual=0.0))
        end
        static_positive,static_negative = snapshots[9],snapshots[25]
        for frequency in PATH_FREQUENCIES_HZ
            push!(result,(; mode,amplitude,frequency,
                times=collect(phases)./(2π*frequency),snapshots,
                max_displacement=isempty(stable_snapshots) ? NaN : maximum(s->s.displacement,stable_snapshots),
                min_stiffness=isempty(stable_snapshots) ? NaN : minimum(s->s.stiffness,stable_snapshots),
                static_positive,static_negative,
                resolved_fraction=count(s->isfinite(s.stiffness),snapshots)/length(snapshots),
                max_residual=maximum(s->s.residual,snapshots),
                stable_fraction=stable_phase/(2π),
                response_ratio=2π*frequency/abs(baseline.growth)))
        end
    end
    return (; result,baseline,reference,is3d)
end

function plot_noise_sweep(sweep)
    fig = Figure(size=(1220,850))
    titles = ("Max stable equilibrium motion (µm)","Minimum stable stiffness / noiseless",
              "Peak transverse field / noiseless |B|","Stable fraction of cycle (%)")
    metrics = (r->1e6*r.max_displacement,r->r.min_stiffness/sweep.baseline.stiffness,
               r->r.max_residual/sweep.reference,r->100r.stable_fraction)
    for i in 1:4
        ax = Axis(fig[cld(i,2),mod1(i,2)];title=titles[i],xlabel="Differential path amplitude (nm)")
        for (mode,color,label) in ((:common,:steelblue,"Common displacement"),
                                  (:mismatch,:firebrick,"Mirror mismatch"))
            rows = filter(r->r.mode===mode && r.frequency==1.,sweep.result)
            lines!(ax,collect(PATH_AMPLITUDES_NM),map(metrics[i],rows);color,label)
            scatter!(ax,collect(PATH_AMPLITUDES_NM),map(metrics[i],rows);color)
        end
        i==1 && axislegend(ax;position=:lt)
    end
    ax = Axis(fig[3,1];title="100 nm common noise · one cycle",xlabel="Time (ms)",
              ylabel="Equilibrium motion (µm)",xscale=Makie.pseudolog10)
    for r in sweep.result
        r.mode===:common && r.amplitude==100. || continue
        lines!(ax,1e3 .* r.times,[1e6s.displacement for s in r.snapshots];label="$(Int(r.frequency)) Hz")
    end
    axislegend(ax;position=:lt,nbanks=2)
    ax2 = Axis(fig[3,2];title="Drive / slowest relaxation rate",xlabel="Noise frequency (Hz)",
               ylabel="2πf / |Re λₛₗₒw|",xscale=log10,yscale=log10)
    rows = filter(r->r.mode===:common && r.amplitude==0.,sweep.result)
    scatterlines!(ax2,[r.frequency for r in rows],[r.response_ratio for r in rows])
    hlines!(ax2,[1.0];color=:gray,linestyle=:dash)
    Label(fig[4,1:2],"Instantaneous force equilibria. Frequency rescales the time axis; atom following and heating require dynamics.";
          fontsize=13)
    return fig
end
