include("study.jl")

function cloud_metrics(r,ids,frames)
    length(ids)>=2 || return (NaN,NaN,NaN)
    positions=hcat([collect(r.trajectories[i][frames[i]]) for i in ids]...)
    velocities=hcat([collect(r.momentum_history[i][frames[i]])./r.config.mass for i in ids]...)
    temperature=r.config.mass/OOT.k_B*mean(var(velocities;dims=2,corrected=false))*1e6
    centered=sqrt(mean(sum(abs2,positions.-mean(positions;dims=2);dims=1)))*1e6
    radius=sqrt(mean(sum(abs2,positions;dims=1)))*1e6
    return temperature,centered,radius
end

function export_case(path)
    raw=deserialize(path)
    r=raw.result
    stem=splitext(path)[1]
    capture=startswith(basename(path),"capture")
    region=raw.region_um*1e-6
    n=r.config.atom_count
    step=r.config.record_interval*r.config.time_step
    first_entry=fill(Inf,n)
    first_departure=fill(Inf,n)
    returned=falses(n)
    frames=ones(Int,n)
    instantaneous=falses(n)
    rows=[]
    open(stem*"_series.csv","w") do io
        println(io,"time_ms,ever_entered,inside,sustained_after_entry,returned,escaped,active,active_T_uK,active_centered_um,active_radius_um,inside_T_uK,inside_centered_um,inside_radius_um")
        for t in range(0.,r.duration;step)
            alive=trues(n)
            for i in 1:n
                frames[i]=max(1,searchsortedlast(r.times[i],t+1e-12))
                alive[i]=!(r.escaped[i] && t>=last(r.times[i])-1e-12) && t<r.loss_times[i]
                p=r.trajectories[i][frames[i]]
                instantaneous[i]=alive[i] && (capture ? norm(p)<=region : maximum(abs,OOT.cell_coordinates(p,r.config))<=region)
                if instantaneous[i]
                    if isinf(first_entry[i])
                        first_entry[i]=t
                    elseif isfinite(first_departure[i])
                        returned[i]=true
                    end
                elseif isfinite(first_entry[i]) && isinf(first_departure[i])
                    first_departure[i]=t
                end
            end
            sustained=capture ? count(i->isfinite(first_entry[i]) && isinf(first_departure[i]),1:n) :
                                count(i->r.first_site_exit[i]>t+1e-12 && alive[i],1:n)
            row=(1000t,count(isfinite,first_entry),count(instantaneous),sustained,count(returned),
                 count(i->r.escaped[i] && !alive[i],1:n),count(alive),
                 cloud_metrics(r,findall(alive),frames)...,cloud_metrics(r,findall(instantaneous),frames)...)
            push!(rows,row)
            println(io,join(row,','))
        end
    end
    open(stem*"_events.csv","w") do io
        println(io,"atom,first_entry_ms,first_departure_ms,reentered,escaped")
        for i in 1:n
            println(io,join((i,1000first_entry[i],1000first_departure[i],returned[i],r.escaped[i]),','))
        end
    end
    open(stem*"_paths.csv","w") do io
        println(io,"atom,time_ms,u_um,v_um,r_um")
        for i in (1,14,27,40,53,66,79,92), (t,p) in zip(r.times[i],r.trajectories[i])
            println(io,join((i,1000t,1e6dot(p,U),1e6dot(p,V),1e6norm(p)),','))
        end
    end
    print(basename(stem)," ",raw.config," effective scalar-corrected kHz=",raw.config.bare-raw.scalar_shift_kHz)
    println(" final row=",last(rows)," first-entry median ms=",
            any(isfinite,first_entry) ? 1000median(filter(isfinite,first_entry)) : NaN)
end

for file in sort(readdir(@__DIR__;join=true))
    endswith(file,".jls") && export_case(file)
end

for test in ("capture","retention")
    paths=[joinpath(@__DIR__,test*"_"*mode*".jls") for mode in ("combined","control")]
    all(isfile,paths) || continue
    a,b=map(path->deserialize(path).result,paths)
    @assert first.(a.trajectories)==first.(b.trajectories)
    @assert first.(a.momentum_history)==first.(b.momentum_history)
    @assert a.config.atom_count==b.config.atom_count==100 && a.duration==b.duration==0.1
    println(test," uses exactly matched initial positions and momenta.")
end
