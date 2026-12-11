include("trajectories.jl")
function main()
    rows=readlines(joinpath(@__DIR__,"secondary_equilibria.csv"))[2:end]
    open(joinpath(@__DIR__,"outer_gravity.csv"),"w") do io
        println(io,"case,total_inward_fraction,total_inward_median_N,total_inward_min_N,central_equilibrium_offset_um")
        for s in cases()
            c=setup(s.a,s.b;s.d,s.waist,s.geometry,aux=false)
            total=[-dot(force(c,r*1e-6.*u),u) for r in (250,300,350) for u in DIRECTIONS]
            sag,found=root_near(r->force(c,r),(0.,0.,0.);radius=40e-6)
            println(io,join((s.name,mean(>(0),total),median(total),minimum(total),found ? 1e6norm(sag) : NaN),','))
        end
    end
    for s in cases()
        path=joinpath(@__DIR__,"capture_$(s.name)_100_19284.jls")
        isfile(path) || continue
        raw=deserialize(path)
        roots=NTuple{3,Float64}[]
        for line in rows
            cols=split(line,',')
            parse(Float64,cols[1])==s.a && parse(Float64,cols[2])==s.b && parse(Int,cols[3])>0 || continue
            push!(roots,Tuple(parse.(Float64,cols[5:7]).*1e-6))
        end
        active=findall(.!raw.escaped .& .!raw.lost)
        nclose=[count(i->any(x->norm(x.-last(raw.positions[i]))<=threshold,roots),active) for threshold in (10e-6,20e-6)]
        println(s.name," active=",length(active)," within 10/20 µm of secondary root = ",nclose)
    end
end
main()
