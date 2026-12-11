include("trajectories.jl")

function moments(raw,idx,frames)
    length(idx)>=2 || return (NaN,NaN,NaN)
    r=hcat([collect(raw.positions[i][frames[i]]) for i in idx]...)
    v=hcat([collect(raw.momenta[i][frames[i]])./raw.metadata.mass for i in idx]...)
    T=raw.metadata.mass/OOT.k_B*mean(var(v;dims=2,corrected=false))*1e6
    centered=1e6sqrt(mean(sum(abs2,r.-mean(r;dims=2);dims=1)))
    radius=1e6sqrt(mean(sum(abs2,r;dims=1)))
    return T,centered,radius
end

function analyze(path)
    t=deserialize(path)
    m=t.metadata
    stem=splitext(path)[1]
    n=m.n
    first_entry=fill(Inf,n)
    entered_at=fill(Inf,n)
    first_exit=fill(Inf,n)
    recaptured=falses(n)
    residence=NamedTuple[]
    newest=zeros(n)
    frames=zeros(Int,n)
    Δ=m.record_interval*m.time_step
    ages=range(0.,m.duration;step=Δ)
    rows=[]
    open(stem*"_series.csv","w") do io
        println(io,"time_ms,injected,active,escaped,electronic_loss,entered,within10,within20,within30,"*
            "within40,sustained40,reentered,cell,cell_sustained,shelved_inside40,new_inside40,"*
            "active_T_uK,active_centered_um,active_radius_um,within40_T_uK,within40_centered_um,within40_radius_um,"*
            "cell_T_uK,cell_centered_um,cell_radius_um")
        for time in ages
            alive=falses(n)
            cell=falses(n)
            escaped=falses(n)
            lost=falses(n)
            radius=fill(Inf,n)
            sustained_cell=falses(n)
            shelved=falses(n)
            for i in 1:n
                age=time-t.birth[i]
                age>=-1e-12 || continue
                frames[i]=max(1,searchsortedlast(t.times[i],age+1e-12))
                escaped[i]=t.escaped[i] && age>=last(t.times[i])-1e-12
                lost[i]=age>=t.loss_times[i]
                alive[i]=!escaped[i] && !lost[i]
                if alive[i]
                    p=t.positions[i][frames[i]]
                    radius[i]=norm(p)
                    cell[i]=maximum(abs,OOT.OOTPhysics.to_grating_frame(p))<=t.cell_half_width
                    sustained_cell[i]=t.first_cell_exit[i]>age
                    shelved[i]=t.states[i][frames[i]]==7
                end
                inside=radius[i]<=40e-6
                if inside && isinf(entered_at[i])
                    if isinf(first_entry[i])
                        first_entry[i]=time
                        newest[i]=time
                    else
                        recaptured[i]=true
                    end
                    entered_at[i]=time
                elseif !inside && isfinite(entered_at[i])
                    a=entered_at[i]
                    push!(residence,(atom=i,entry_ms=1000a,exit_ms=1000time,
                        residence_ms=1000(time-a),right_censored=false,
                        terminal=escaped[i] ? "escape" : lost[i] ? "electronic_loss" : "exit"))
                    first_exit[i]=min(first_exit[i],time)
                    entered_at[i]=Inf
                end
            end
            r40=radius.<=40e-6
            row=(1000time,count(x->x<=time+1e-12,t.birth),count(alive),count(escaped),count(lost),
                 count(isfinite,first_entry),count(<=(10e-6),radius),count(<=(20e-6),radius),
                 count(<=(30e-6),radius),count(r40),count(i->r40[i] && isinf(first_exit[i]),1:n),
                 count(recaptured),count(cell),count(sustained_cell),count(shelved .& r40),
                 count(i->r40[i] && time-newest[i]<.01,1:n),
                 moments(t,findall(alive),frames)...,moments(t,findall(r40),frames)...,
                 moments(t,findall(cell),frames)...)
            push!(rows,row)
            println(io,join(row,','))
        end
    end
    for i in 1:n
        a=entered_at[i]
        isfinite(a) && push!(residence,(atom=i,entry_ms=1000a,exit_ms=1000m.duration,
            residence_ms=1000(m.duration-a),right_censored=true,terminal="end"))
    end
    open(stem*"_residence.csv","w") do io
        println(io,"atom,entry_ms,exit_ms,residence_ms,right_censored,terminal")
        foreach(r->println(io,join(values(r),',')),residence)
    end
    open(stem*"_events.csv","w") do io
        println(io,"atom,birth_ms,first_entry_ms,entry_speed_m_s,entry_vx_m_s,entry_vy_m_s,entry_vz_m_s,returned,terminal_escape_ms,loss_ms,shelving_count,auxiliary_scattering_count")
        for i in 1:n
            speed=NaN; v=(NaN,NaN,NaN)
            if isfinite(first_entry[i])
                idx=max(1,searchsortedlast(t.times[i],first_entry[i]-t.birth[i]+1e-12))
                v=t.momenta[i][idx]./m.mass
                speed=norm(v)
            end
            escape=t.escaped[i] && last(t.times[i])+t.birth[i]<=m.duration ? 1000(last(t.times[i])+t.birth[i]) : Inf
            count_shelving=count(x->x+t.birth[i]<=m.duration,t.shelving_times[i])
            aux_events=m.test===:loading ? NaN : t.auxiliary_photon_stats[i].events
            vals=(i,1000t.birth[i],1000first_entry[i],speed,v...,recaptured[i],escape,
                  1000(t.loss_times[i]+t.birth[i]),count_shelving,aux_events)
            println(io,join(vals,','))
        end
    end
    open(stem*"_paths.csv","w") do io
        println(io,"atom,time_ms,u_um,v_um,r_um")
        for i in unique(round.(Int,range(1,n;length=min(n,8))))
            for (time,p) in zip(t.times[i],t.positions[i])
                time+t.birth[i]<=m.duration+1e-12 || break
                println(io,join((i,1000(time+t.birth[i]),1e6dot(p,U),1e6dot(p,V),1e6norm(p)),','))
            end
        end
    end
    return last(rows)
end

function verify_matched_launches(paths)
    references=Dict()
    for path in paths
        raw=deserialize(path)
        m=raw.metadata
        key=(m.test,m.n,m.seed,m.duration)
        launch=(first.(raw.positions),first.(raw.momenta),raw.birth)
        if haskey(references,key)
            @assert launch==references[key] "launch mismatch in $(basename(path))"
        else
            references[key]=launch
        end
    end
end

function summary(paths;outdir=@__DIR__)
    verify_matched_launches(paths)
    open(joinpath(outdir,"summary.csv"),"w") do io
        println(io,"file,power_mW,displaced_mW,bare_kHz,effective_kHz,n,duration_ms,entered,within10,within20,within30,within40,sustained40,reentered,escaped,cell,cell_sustained,region_T_uK,region_centered_um,region_radius_um")
        for path in paths
            raw=deserialize(path)
            row=analyze(path)
            m=raw.metadata
            moment_range=m.test===:retention ? (23:25) : (20:22)
            vals=(basename(path),m.setting.a,m.setting.d,m.setting.b,m.center_effective_kHz,m.n,
                  1000m.duration,row[6:12]...,row[4],row[13:14]...,row[moment_range]...)
            println(io,join(vals,','))
        end
    end
end

if abspath(PROGRAM_FILE)==@__FILE__
    files=filter(p->occursin(r"^(capture|retention|loading)_.*\.jls$",basename(p)),readdir(@__DIR__;join=true))
    summary(files)
end
