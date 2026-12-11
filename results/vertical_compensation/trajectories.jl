include("scan.jl")

function maps(s,eps,outdir)
    base=setup(s.a,s.b;s.d,aux=false)
    c=imbalance_config(base,eps,s.b)
    xy=range(-350.,350.;length=101)
    data=Matrix{NTuple{4,Float64}}(undef,length(xy),length(xy))
    Threads.@threads for j in eachindex(xy)
        for i in eachindex(xy)
            sc,total=forces(c,1e-6.*(xy[i].*U.+xy[j].*V))
            data[i,j]=(dot(sc,U),dot(sc,V),dot(total,U),dot(total,V))
        end
    end
    open(joinpath(outdir,"force_$(s.name).csv"),"w") do io
        println(io,"u_um,v_um,sc_u_N,sc_v_N,total_u_N,total_v_N")
        for j in eachindex(xy),i in eachindex(xy)
            println(io,join((xy[i],xy[j],data[i,j]...),','))
        end
    end
end

function matched_static(settings,outdir)
    open(joinpath(outdir,"matched_stationary.csv"),"w") do io
        println(io,"case,condition,"*join(COLUMNS,','))
        for (;setting,eps) in settings
            s=setting
            base=setup(s.a,s.b;s.d,aux=false)
            outer=[prepared_point(base,r) for r in POSITIONS]
            origin=prepared_point(base,(0.,0.,0.))
            ref=evaluate(base,origin).sc[3]
            cases=(("balanced",base,0.),
                   ("biased",imbalance_config(base,eps,s.b),eps),
                   ("zero_g",setup(s.a,s.b;s.d,aux=false,gravity=(0.,0.,0.)),0.))
            for (name,c,e) in cases
                q=measure(c,s.d,s.a,s.b,e,outer,origin,ref;full=true)
                println(io,join((s.name,name,q.row...),','))
            end
        end
    end
end

const VALIDATION_IMBALANCE=0.02

function run_validation()
    outdir=mkpath(joinpath(DIRECTORY,"imbalance_2percent"))
    inputs=readlines(joinpath(DIRECTORY,"selected.csv"))[2:end]
    settings=map(inputs) do row
        id,d,a,b=split(row,',')[1:4]
        d,a,b=parse.(Float64,(d,a,b))
        eps=VALIDATION_IMBALANCE
        (;setting=(;name="v"*id,a,b,d,waist=120e-6,geometry=:combined),eps)
    end
    matched_static(settings,outdir)
    for (;setting,eps) in settings
        maps(setting,eps,outdir)
    end
    paths=String[]
    for (;setting,eps) in settings
        for (suffix,imbalance,gravity) in (("balanced",0.,GRAVITY),("biased",eps,GRAVITY),
                                          ("zero_g",0.,(0.,0.,0.)))
            s=merge(setting,(;name=setting.name*"_"*suffix))
            for test in (:capture,:retention)
                path=run_trajectory(s,test;outdir,gravity,imbalance)
                push!(paths,path)
                summary(paths;outdir)
            end
        end
    end
end

if abspath(PROGRAM_FILE)==@__FILE__
    run_validation()
end
