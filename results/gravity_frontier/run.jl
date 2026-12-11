include("scan.jl")
include("../continuous_combined/analyze.jl")

function secondary_roots(c,center)
    f(r,v=(0.,0.,0.))=force(c,r,v)
    roots=NTuple{3,Float64}[]
    for radius in (75.,175.,300.),u in DIRECTIONS
        start=radius*1e-6.*u
        r,ok=root_near(f,start;radius=150e-6)
        ok && 40e-6<norm(r.-center) && norm(r)<=350e-6 || continue
        any(x->norm(x.-r)<1e-6,roots) && continue
        maximum(real,mechanics(f,r).modes)<0 && push!(roots,r)
    end
    return roots
end

function select_cases()
    candidates=deserialize(joinpath(OUT,"pareto.jls"))
    # Keep representatives across displaced power and distinct regions of the force frontier.
    shortlist=NamedTuple[]
    for d in DISPLACED
        rows=filter(x->x.row[2]==d && x.row[7]<=12 && x.row[1]>0,candidates)
        isempty(rows) && continue
        sort!(rows;by=x->x.row[12])
        for idx in unique(round.(Int,range(1,length(rows);length=min(12,length(rows)))))
            push!(shortlist,rows[idx])
        end
    end
    indexed=Vector{NamedTuple}(undef,length(shortlist))
    Threads.@threads for i in eachindex(shortlist)
        q=shortlist[i]
        a,d,b=q.row[1:3]
        roots=secondary_roots(setup(a,b;d,aux=false),q.r)
        indexed[i]=(;q,roots)
    end
    opt(x)=(objectives(x.q)...,-length(x.roots),x.q.row[11])
    admissible=[x for x in indexed if !any(y->dominates(opt(y),opt(x)),indexed)]
    open(joinpath(OUT,"pareto_with_secondary.csv"),"w") do io
        println(io,join((CSV_COLUMNS...,"secondary_count"),','))
        foreach(x->println(io,join((x.q.row...,length(x.roots)),',')),admissible)
    end
    open(joinpath(OUT,"secondary_equilibria.csv"),"w") do io
        println(io,"angled_mW,displaced_mW,bare_kHz,count,x_um,y_um,z_um")
        for x in indexed
            isempty(x.roots) && println(io,join((x.q.row[1:3]...,0,NaN,NaN,NaN),','))
            foreach(r->println(io,join((x.q.row[1:3]...,length(x.roots),1e6.*r...),',')),x.roots)
        end
    end
    isempty(admissible) && error("no near-center Pareto points")
    # Include the best all-inward setting at each available displaced power,
    # followed by remaining tradeoff representatives.
    selections=NamedTuple[]
    for d in DISPLACED
        possible=filter(x->x.q.row[2]==d && x.q.row[13]>0,admissible)
        isempty(possible) && (possible=filter(x->x.q.row[2]==d && x.q.row[14]>=.95,admissible))
        isempty(possible) || push!(selections,argmax(x->(x.q.row[8],-length(x.roots)),possible))
    end
    remaining=filter(x->!(x in selections),admissible)
    for objective in (x->(x.q.row[13],-length(x.roots)),
                      x->(-length(x.roots),x.q.row[11],x.q.row[12]),
                      x->(x.q.row[8],x.q.row[14]))
        isempty(remaining) && break
        length(selections)>=5 && break
        best=argmax(objective,remaining)
        push!(selections,best)
        filter!(!=(best),remaining)
    end
    open(joinpath(OUT,"selected.csv"),"w") do io
        println(io,"case,angled_mW,displaced_mW,bare_kHz,secondary_count")
        for (i,x) in enumerate(selections)
            println(io,join((i,x.q.row[1:3]...,length(x.roots)),','))
        end
    end
    return [(;name="g$(i)",a=x.q.row[1],d=x.q.row[2],b=x.q.row[3],
             waist=120e-6,geometry=:combined) for (i,x) in enumerate(selections)]
end

function export_force(s)
    xy=range(-350.,350.;length=101)
    c=setup(s.a,s.b;s.d,aux=false)
    data=Matrix{NTuple{4,Float64}}(undef,length(xy),length(xy))
    Threads.@threads for j in eachindex(xy)
        for i in eachindex(xy)
            sc,total=forces(c,1e-6.*(xy[i].*U.+xy[j].*V))
            data[i,j]=(dot(sc,U),dot(sc,V),dot(total,U),dot(total,V))
        end
    end
    open(joinpath(OUT,"force_$(s.name).csv"),"w") do io
        println(io,"u_um,v_um,sc_u_N,sc_v_N,total_u_N,total_v_N")
        for j in eachindex(xy),i in eachindex(xy)
            println(io,join((xy[i],xy[j],data[i,j]...),','))
        end
    end
end

function export_mechanics()
    files=filter(p->occursin(r"^scan_.*mW\.jls$",basename(p)),readdir(OUT;join=true))
    open(joinpath(OUT,"equilibrium_mechanics.csv"),"w") do io
        cols=("angled_mW","displaced_mW","bare_kHz","resolved","x_um","y_um","z_um",
              ("K$(i)$(j)_N_m" for j in 1:3 for i in 1:3)...,
              ("D$(i)$(j)_kg_s" for j in 1:3 for i in 1:3)...,
              ("principal_k$(i)_N_m" for i in 1:3)...,
              ("principal_beta$(i)_kg_s" for i in 1:3)...,
              ("mode$(i)_$(p)_per_s" for p in ("real","imag") for i in 1:6)...)
        println(io,join(cols,','))
        for path in files,q in deserialize(path)
            prefix=(q.row[1:3]...,q.row[5])
            if isnothing(q.m)
                println(io,join((prefix...,fill(NaN,length(cols)-length(prefix))...),','))
                continue
            end
            (;K,D,modes)=q.m
            vals=((1e6.*q.r)...,vec(K)...,vec(D)...,
                eigvals(Symmetric((K+K')/2))...,eigvals(Symmetric((D+D')/2))...,
                real.(modes)...,imag.(modes)...)
            println(io,join((prefix...,vals...),','))
        end
    end
end

function run_study()
    export_mechanics()
    selected=select_cases()
    println("Selected trajectory settings: ",selected)
    flush(stdout)
    foreach(export_force,selected)
    success(`python3 $(joinpath(OUT,"plot.py"))`) || @warn "Could not refresh force-map figures"
    paths=String[]
    rank=NamedTuple[]
    for s in selected
        c=run_trajectory(s,:capture;outdir=OUT)
        cr=analyze(c)
        push!(paths,c)
        r=run_trajectory(s,:retention;outdir=OUT)
        rr=analyze(r)
        push!(paths,r)
        push!(rank,(;s,score=(sqrt(cr[7]*rr[14]),cr[11],cr[7]+rr[14],cr[6])))
        summary(paths;outdir=OUT)
    end
    sort!(rank;by=x->x.score,rev=true)
    for x in rank[1:min(2,length(rank))]
        s=merge(x.s,(;name=x.s.name*"_zero_g"))
        for test in (:capture,:retention)
            push!(paths,run_trajectory(s,test;outdir=OUT,gravity=(0.,0.,0.)))
        end
        summary(paths;outdir=OUT)
    end
end

if abspath(PROGRAM_FILE)==@__FILE__
    run_study()
end
