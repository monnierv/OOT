include("../continuous_combined/analyze.jl")

function core_temperature(raw,indices,frames)
    ordered=sort(indices;by=i->sum(abs2,raw.positions[i][frames[i]]))
    core=ordered[1:cld(length(ordered),2)]
    return length(core),length(core)>=5 ? first(moments(raw,core,frames)) : NaN
end

for mode in ("capture","retention"), power in (206,309,412)
    stem="$(mode)_d$(power)_100_19284"
    raw=deserialize(joinpath(@__DIR__,stem*".jls"))
    m=raw.metadata
    open(joinpath(@__DIR__,stem*"_core_temperature.csv"),"w") do io
        println(io,"time_ms,active_core_count,active_T_uK,central_core_count,central_T_uK")
        for t in range(0.,m.duration;step=m.time_step*m.record_interval)
            frames=[max(1,searchsortedlast(times,t+1e-12)) for times in raw.times]
            active=findall(i->t<raw.loss_times[i] &&
                !(raw.escaped[i] && t>=last(raw.times[i])-1e-12),1:m.n)
            central=filter(active) do i
                r=raw.positions[i][frames[i]]
                mode=="capture" ? norm(r)<=40e-6 :
                    maximum(abs,OOT.OOTPhysics.to_grating_frame(r))<=raw.cell_half_width
            end
            println(io,join((1000t,core_temperature(raw,active,frames)...,
                core_temperature(raw,central,frames)...),','))
        end
    end
end
