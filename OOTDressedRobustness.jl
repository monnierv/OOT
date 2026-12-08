const DRESSED_PATH_OFFSETS = (0.,1.,5.,10.,25.,50.,100.)
const DRESSED_POWER_MISMATCH = (0.,0.1,1.,5.,10.,25.,50.)
const STATIC_AXIS_PATTERNS = [
    Tuple(p) for p in Iterators.product((-1.,0.,1.),(-1.,0.,1.),(-1.,0.,1.))
    if any(!iszero,p)
]

function dressed_robust_cases()
    zeros3 = (0.,0.,0.)
    cases = [(; category=:baseline,path_nm=0.,power_pct=0.,offsets=zeros3,mismatch=zeros3)]
    for (category,levels) in ((:path,DRESSED_PATH_OFFSETS[2:end]),
                              (:power,DRESSED_POWER_MISMATCH[2:end]))
        for level in levels, pattern in STATIC_AXIS_PATTERNS
            path_nm = category===:path ? level : 0.
            power_pct = category===:power ? level : 0.
            push!(cases,(;category,path_nm,power_pct,offsets=path_nm .* pattern,
                          mismatch=power_pct .* pattern))
        end
    end
    # Cross every nonzero amplitude with independent signs and axis supports.
    # Include matching, opposite, and rotated power patterns at each path pattern.
    for path_nm in DRESSED_PATH_OFFSETS[2:end], power_pct in DRESSED_POWER_MISMATCH[2:end]
        for p in STATIC_AXIS_PATTERNS
            for q in unique((p,.-p,(p[2],p[3],p[1])))
                push!(cases,(;category=:combined,path_nm,power_pct,
                              offsets=path_nm .* p,mismatch=power_pct .* q))
            end
        end
    end
    # Exercise unequal settings on different axes as well. The six cyclic
    # assignments keep each nonzero level on each axis with both signs.
    for i in 1:6, j in 1:6
        offsets = ntuple(a->(-1)^(a+j)*DRESSED_PATH_OFFSETS[1+mod1(i+2a,6)],3)
        mismatch = ntuple(a->(-1)^(i+a)*DRESSED_POWER_MISMATCH[1+mod1(j+3a,6)],3)
        push!(cases,(;category=:mixed_levels,path_nm=maximum(abs,offsets),
                      power_pct=maximum(abs,mismatch),offsets,mismatch))
    end
    return cases
end

function dressed_robust_case(config,case; nodes=7,work_nodes=49)
    pairs = transverse_offsets(config.pairs,case.offsets,case.mismatch./100)
    perturbed = merge(config,(;pairs))
    widths = central_noise_widths(pairs)
    offset = ntuple(3) do i
        p = only(filter(p->OOTPhysics.grating_index(p)==i,pairs))
        -case.offsets[i]*1e-9/(2sin(p.beam.half_angle))
    end
    center = OOTPhysics.grating_position(pairs,offset)
    r = dressed_equilibrium(perturbed,true,widths;center,required=false)
    if isnothing(r)
        for direction in STATIC_AXIS_PATTERNS
            guess = center .+ OOTPhysics.grating_position(pairs,0.5 .* direction .* widths)
            r = dressed_equilibrium(perturbed,true,widths;center,guess,required=false)
            isnothing(r) || break
        end
    end
    axes = map(w->range(-w,w;length=nodes),widths)
    cell = [dressed_response(perturbed,center .+ OOTPhysics.grating_position(pairs,p),true;detunings_only=true) for p in Iterators.product(axes...)]
    detuning = (minimum(first,cell),maximum(last,cell))
    if isnothing(r)
        missing3 = (NaN,NaN,NaN)
        return (;case...,found=false,r=missing3,displacement=NaN,envelope_displacement=NaN,
                stiffness=missing3,damping=missing3,growth=NaN,work=((NaN,NaN),(NaN,NaN),(NaN,NaN)),
                detuning,blue=last(detuning)>0.)
    end
    J,D = dressed_matrices(perturbed,r,true)
    K = eigen(Symmetric(-(J+J')/2))
    damping = Tuple(diag(K.vectors'*D*K.vectors))
    growth = dressed_coupled_growth(perturbed,r,true)
    work = ntuple(3) do i
        axis = K.vectors[:,i]
        ntuple(j->dressed_escape(perturbed,r,(2j-3)*axis,widths,true;center,nodes=work_nodes),2)
    end
    return (;case...,found=true,r=Tuple(r),displacement=norm(r),envelope_displacement=norm(r.-center),
            stiffness=Tuple(K.values),damping,growth,work,detuning,blue=last(detuning)>0.)
end

function dressed_robustness(; nodes=7,work_nodes=49)
    config = dressed_baseline()
    cases = dressed_robust_cases()
    baseline = dressed_robust_case(config,first(cases);nodes,work_nodes)
    rows = Vector{typeof(baseline)}(undef,length(cases))
    rows[1] = baseline
    Threads.@threads for i in 2:length(cases)
        rows[i] = dressed_robust_case(config,cases[i];nodes,work_nodes)
        yield()
    end
    return rows
end

function plot_dressed_robustness(rows=dressed_robustness())
    fig = Figure(size=(1300,940))
    baselines = first(rows)
    selectors = ((r->1e6*r.displacement,"Equilibrium displacement (µm)"),
                 (r->minimum(r.stiffness)/minimum(baselines.stiffness),"Weakest stiffness / baseline"),
                 (r->minimum(r.damping)/minimum(baselines.damping),"Weakest damping / baseline"),
                 (r->r.growth,"Largest coupled growth rate (s⁻¹)"),
                 (r->minimum(minimum,r.work),"Smallest principal-ray work (µK)"),
                 (r->last(r.detuning)/1e3,"Bluest sampled transition (kHz)"))
    for (i,(quantity,label)) in enumerate(selectors)
        row,col = fldmod1(i,2)
        ax = Axis(fig[row,2col-1];xlabel="Max absolute path offset (nm)",
                  ylabel="Max absolute power mismatch (%)",
                  xticks=(1:7,string.(collect(DRESSED_PATH_OFFSETS))),
                  yticks=(1:7,string.(collect(DRESSED_POWER_MISMATCH))))
        summary = [begin
            group = filter(r->r.path_nm==p && r.power_pct==s && (i==6 || r.found),rows)
            isempty(group) ? NaN : i in (2,3,5) ? minimum(quantity,group) : maximum(quantity,group)
        end for p in DRESSED_PATH_OFFSETS,s in DRESSED_POWER_MISMATCH]
        hm = heatmap!(ax,1:7,1:7,summary)
        Colorbar(fig[row,2col],hm;label)
    end
    println("Dressed static cases: ",length(rows),
            "; unresolved: ",count(r->!r.found,rows),"; unstable: ",count(r->r.growth>=0.,rows),
            "; sampled blue transitions: ",count(r->r.blue,rows))
    return (;fig,rows)
end

function write_dressed_robustness(io,rows)
    println(io,"category,path_nm,power_pct,offset_x_nm,offset_y_nm,offset_z_nm,mismatch_x_pct,mismatch_y_pct,mismatch_z_pct,equilibrium_found,eq_x_m,eq_y_m,eq_z_m,displacement_m,envelope_residual_m,stiffness_1,stiffness_2,stiffness_3,damping_1,damping_2,damping_3,coupled_growth_per_s,work_1_minus_uK,work_1_plus_uK,work_2_minus_uK,work_2_plus_uK,work_3_minus_uK,work_3_plus_uK,min_detuning_Hz,max_detuning_Hz,blue")
    for r in rows
        fields = (r.category,r.path_nm,r.power_pct,r.offsets...,r.mismatch...,r.found,r.r...,
                  r.displacement,r.envelope_displacement,r.stiffness...,r.damping...,r.growth,
                  Iterators.flatten(r.work)...,r.detuning...,r.blue)
        println(io,join(fields,','))
    end
end
