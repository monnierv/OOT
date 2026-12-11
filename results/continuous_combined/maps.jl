include("trajectories.jl")
const ROOT_SEEDS=[(r*1e-6).*dir for r in (75.,175.,300.) for dir in DIRECTIONS]

function secondary_search()
    scan=deserialize(joinpath(@__DIR__,"stationary.jls"))
    results=Vector{Vector{NamedTuple}}(undef,length(scan))
    Threads.@threads for i in eachindex(scan)
        a,b=scan[i].row[1:2]
        c=setup(a,b;aux=false)
        f(r,v=(0.,0.,0.))=force(c,r,v)
        found=NamedTuple[]
        for p in ROOT_SEEDS
            root,resolved=root_near(f,p;radius=160e-6)
            resolved && 40e-6<norm(root)<=350e-6 || continue
            any(q->norm(q.position.-root)<1e-6,found) && continue
            m=mechanics(f,root)
            rate=maximum(real,m.modes)
            rate<0 || continue
            push!(found,(;position=root,rate,m))
        end
        results[i]=found
    end
    open(joinpath(@__DIR__,"secondary_equilibria.csv"),"w") do io
        println(io,"angled_mW,bare_kHz,stable_count,seeds,x_um,y_um,z_um,max_mode_per_s")
        for (i,s) in enumerate(scan)
            a,b=s.row[1:2]
            found=results[i]
            if isempty(found)
                println(io,join((a,b,0,length(ROOT_SEEDS),NaN,NaN,NaN,NaN),','))
            else
                foreach(q->println(io,join((a,b,length(found),length(ROOT_SEEDS),1e6.*q.position...,q.rate),',')),found)
            end
        end
    end
end

function export_force_maps()
    xy=range(-350.,350.;length=101)
    for s in cases()
        c=setup(s.a,s.b;s.d,s.waist,s.geometry,aux=false)
        field=Matrix{NTuple{2,Float64}}(undef,length(xy),length(xy))
        Threads.@threads for j in eachindex(xy)
            for i in eachindex(xy)
                r=1e-6.*(xy[i].*U.+xy[j].*V)
                f=stationary(c,r)
                field[i,j]=(dot(f,U),dot(f,V))
            end
        end
        open(joinpath(@__DIR__,"force_$(s.name).csv"),"w") do io
            println(io,"u_um,v_um,Fu_N,Fv_N")
            for j in eachindex(xy),i in eachindex(xy)
                println(io,join((xy[i],xy[j],field[i,j]...),','))
            end
        end
    end
end
if abspath(PROGRAM_FILE)==@__FILE__
    export_force_maps()
    secondary_search()
end
