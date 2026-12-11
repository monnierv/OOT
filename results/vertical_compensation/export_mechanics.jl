using Serialization, LinearAlgebra
for name in ("initial","refined","pareto")
    path=joinpath(@__DIR__,name*".jls")
    isfile(path) || continue
    rows=deserialize(path)
    open(joinpath(@__DIR__,name*"_mechanics.csv"),"w") do io
        cols=("displaced_mW","angled_mW","bare_kHz","imbalance","resolved","x_um","y_um","z_um",
              ("K$(i)$(j)_N_m" for j in 1:3 for i in 1:3)...,
              ("D$(i)$(j)_kg_s" for j in 1:3 for i in 1:3)...,
              ("mode$(i)_$(v)_per_s" for v in ("real","imag") for i in 1:6)...)
        println(io,join(cols,','))
        for q in rows
            prefix=(q.row[1:4]...,q.row[6])
            if isnothing(q.m)
                println(io,join((prefix...,fill(NaN,length(cols)-length(prefix))...),','))
                continue
            end
            (;K,D,modes)=q.m
            vals=((1e6.*q.r)...,vec(K)...,vec(D)...,real.(modes)...,imag.(modes)...)
            println(io,join((prefix...,vals...),','))
        end
    end
end
