include("scan.jl")

function grouped(points;full=false)
    groups=Dict{Tuple{Float64,Float64},Vector{NTuple{2,Float64}}}()
    for (d,a,b,eps) in points
        push!(get!(groups,(d,a),NTuple{2,Float64}[]),(b,eps))
    end
    keys_sorted=sort!(collect(keys(groups)))
    blocks=Vector{Vector{NamedTuple}}(undef,length(keys_sorted))
    done=Threads.Atomic{Int}(0)
    coarse_dirs=filter(v->count(!iszero,v)!=2,DIRECTIONS)
    positions=full ? POSITIONS : [r*1e-6.*u for r in (250.,300.,350.) for u in coarse_dirs]
    Threads.@threads for i in eachindex(keys_sorted)
        d,a=keys_sorted[i]
        base=setup(a,-500.;d,aux=false)
        outer=[prepared_point(base,r) for r in positions]
        origin=prepared_point(base,(0.,0.,0.))
        results=NamedTuple[]
        for (b,eps) in groups[(d,a)]
            c=imbalance_config(base,eps,b)
            ref=evaluate(imbalance_config(base,0.,b),origin).sc[3]
            push!(results,measure(c,d,a,b,eps,outer,origin,ref;full))
        end
        blocks[i]=results
        n=Threads.atomic_add!(done,1)+1
        println(full ? "Fine " : "Coarse ",n,"/",length(keys_sorted)," optical setups"); flush(stdout)
    end
    return vcat(blocks...)
end

merit(q)=(q.row[9],q.row[16],q.row[17],q.row[18],q.row[19],-q.row[8])
function frontier_compensation(rows)
    candidates=filter(q->q.row[7]==1,rows)
    filter(q->!any(x->dominates(merit(x),merit(q)),candidates),candidates)
end

function representative(rows;per_power=6)
    picked=NamedTuple[]
    for d in (206.,309.,412.)
        slice=filter(q->q.row[1]==d && q.row[7]==1,rows)
        for target in (q->(q.row[19],q.row[17],q.row[9]),
                       q->(q.row[17],q.row[9],q.row[19]),
                       q->(q.row[9],q.row[19]),
                       q->(q.row[16],q.row[19]),
                       q->(-q.row[8],q.row[19]),
                       q->(q.row[2],q.row[18],q.row[19]))
            isempty(slice) || push!(picked,argmax(target,slice))
        end
    end
    return unique(picked)
end

function main_expanded()
    coarse_path=joinpath(DIRECTORY,"coarse.jls")
    coarse=if isfile(coarse_path)
        deserialize(coarse_path)
    else
        edges=Dict(206. => -850.,309. => -1060.,412. => -1260.)
        grid=[(d,a,b,eps) for d in (206.,309.,412.) for a in 0.:.5:8.
              for b in sort!(unique([collect(-400.:-40.:edges[d]);edges[d]])) for eps in IMBALANCES]
        rows=grouped(grid)
        save_scan(rows,"coarse")
        rows
    end
    front=frontier_compensation(coarse)
    seeds=representative(filter(q->q.row[4]>0,front))
    fine=unique([(q.row[1],a,b,e) for q in seeds
          for a in (q.row[2]-.5,q.row[2],q.row[2]+.5) for b in q.row[3].+(-10.,0.,10.)
          for e in unique((0.,q.row[4],clamp(q.row[4]-.01,0.,.25),clamp(q.row[4]+.01,0.,.25)))
          if 0<=a<=8 && b<=-400 && b>=Dict(206. => -850.,309. => -1060.,412. => -1260.)[q.row[1]]])
    fine_path=joinpath(DIRECTORY,"refined.jls")
    precise=isfile(fine_path) ? deserialize(fine_path) : grouped(fine;full=true)
    save_scan(precise,"refined")
    ref_front=frontier_compensation(precise)
    save_scan(ref_front,"pareto")
    admissible(q)=q.row[2]>0 && q.row[4]>0 && q.row[7]==1 && q.row[8]<=12 && q.row[17]>0
    broad=filter(q->admissible(q) && q.row[19]>=300,precise)
    anchors=NamedTuple[]
    for d in (206.,309.,412.)
        subset=filter(q->q.row[1]==d,broad)
        isempty(subset) || push!(anchors,argmax(q->q.row[9],subset))
    end
    stiff=filter(admissible,precise)
    isempty(stiff) || push!(anchors,argmax(q->q.row[9],stiff))
    shortlist=unique(vcat(anchors,representative(filter(admissible,ref_front))))
    tested=Vector{NamedTuple}(undef,length(shortlist))
    Threads.@threads for i in eachindex(shortlist)
        q=shortlist[i]
        d,a,b,eps=q.row[1:4]
        c=imbalance_config(setup(a,b;d,aux=false),eps,b)
        tested[i]=(;q,roots=secondary_roots(c,q.r))
    end
    open(joinpath(DIRECTORY,"secondary_finalists.csv"),"w") do io
        println(io,"displaced_mW,angled_mW,bare_kHz,imbalance,root_count,x_um,y_um,z_um")
        for x in tested
            isempty(x.roots) && println(io,join((x.q.row[1:4]...,0,NaN,NaN,NaN),','))
            foreach(r->println(io,join((x.q.row[1:4]...,length(x.roots),1e6.*r...),',')),x.roots)
        end
    end
    # Cover the broadest validated configurations and the high-stiffness limit
    # while avoiding displaced-only or strongly displaced equilibria.
    selected=[only(filter(x->x.q===anchor,tested)) for anchor in first(anchors,min(3,length(anchors)))]
    open(joinpath(DIRECTORY,"selected.csv"),"w") do io
        println(io,"case,"*join(COLUMNS,',')*",secondary_count")
        for (i,x) in enumerate(selected)
            println(io,join((i,x.q.row...,length(x.roots)),','))
        end
    end
    println("Selected ",length(selected)," settings"); flush(stdout)
end

if abspath(PROGRAM_FILE)==@__FILE__
    main_expanded()
end
