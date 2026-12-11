include("../continuous_combined/scan.jl")
const OUT= @__DIR__
const SHELLS=(20.,40.,60.,80.,100.,125.,150.,175.,200.,225.,250.,275.,300.,325.,350.)
const DISPLACED=(206.,309.,412.,618.)
const ANGLED=0.:.5:8.
const CSV_COLUMNS=("angled_mW","displaced_mW","bare_kHz","effective_kHz","resolved","stable",
    "sag_um","weak_k","weak_beta","max_rate","contiguous_um","outer_median","outer_min",
    "outer_inward","up_sc","up_total",
    (string("r",Int(r),"_",key) for r in SHELLS for key in
        ("sc_median","sc_min","sc_inward","total_median","total_min","total_inward"))...)

function forces(c,r)
    s=OOT.dressed_stationary(c,r,(0.,0.,0.))
    ds=OOT.stark_derivatives(r,c.trap)
    gravity=c.mass.*OOT.gravity_vector(c)
    f=ntuple(i->s.force[i]+gravity[i]-OOT.OOTPhysics.HBAR*
        sum(real(tr(ρ*h)) for (ρ,h) in zip(s.densities,ds[i])),3)
    return s.force,f
end

function evaluate_case(point)
    a,d,b=point
    c=setup(a,b;d,aux=false)
    f(r,v=(0.,0.,0.))=force(c,r,v)
    r,resolved=root_near(f,(0.,0.,0.);radius=75e-6)
    m=resolved ? mechanics(f,r) : nothing
    rate=resolved ? maximum(real,m.modes) : NaN
    k=resolved ? eigmin(Symmetric((m.K+m.K')/2)) : NaN
    beta=resolved ? eigmin(Symmetric((m.D+m.D')/2)) : NaN
    stable=resolved && rate<0 && k>0 && beta>0
    shells=map(SHELLS) do radius
        map(DIRECTIONS) do dir
            sc,total=forces(c,radius*1e-6.*dir)
            (;sc=-dot(sc,dir),total=-dot(total,dir),sc_up=sc[3],up=total[3])
        end
    end
    outer=vcat(shells[findall(>=(250.),SHELLS)]...)
    all_samples=vcat(shells...)
    metrics(x)=(median(x),minimum(x),mean(>(0),x))
    contiguous=NaN
    if resolved
        contiguous=0.
        for radius in (5.,10.,15.,SHELLS...)
            all(u->dot(f(r.+radius*1e-6.*u),u)<0,DIRECTIONS) || break
            contiguous=radius
        end
    end
    base=(a,d,b,b-scalar_shift_kHz(c),Int(resolved),Int(stable),resolved ? 1e6norm(r) : NaN,
          k,beta,rate,contiguous,metrics(getproperty.(outer,:total))...,
          maximum(x->x.sc_up,all_samples),maximum(x->x.up,all_samples))
    row=(base...,Iterators.flatten((metrics(getproperty.(s,:sc))...,
                                    metrics(getproperty.(s,:total))...) for s in shells)...)
    return (;row,r,m)
end

function write_scan(points,name)
    path=joinpath(OUT,name*".jls")
    isfile(path) && return deserialize(path)
    output=Vector{NamedTuple}(undef,length(points))
    done=Threads.Atomic{Int}(0)
    Threads.@threads for i in eachindex(points)
        output[i]=evaluate_case(points[i])
        n=Threads.atomic_add!(done,1)+1
        if n%100==0 || n==length(points)
            println(name," ",n,"/",length(points)); flush(stdout)
        end
    end
    open(joinpath(OUT,name*".csv"),"w") do io
        println(io,join(CSV_COLUMNS,','))
        foreach(x->println(io,join(x.row,',')),output)
    end
    serialize(path*".tmp",output)
    mv(path*".tmp",path;force=true)
    return output
end

dominates(a,b)=all(a.>=b) && any(a.>b)
function objectives(x)
    r=x.row
    (r[8],r[12],r[13],r[14],-r[7],-r[1]-r[2])
end
function frontier(rows)
    candidates=filter(x->x.row[6]==1,rows)
    [x for x in candidates if !any(y->dominates(objectives(y),objectives(x)),candidates)]
end

function main()
    output=NamedTuple[]
    for d in DISPLACED
        # Extend the red edge by the displaced family’s additional center scalar shift.
        shift=scalar_shift_kHz(setup(0.,-500.;d,aux=false))-scalar_shift_kHz(setup(0.,-500.;aux=false))
        edge=-850. + 10floor(shift/10)
        cases=[(a,d,b) for a in ANGLED for b in edge:10.:-400.]
        append!(output,write_scan(cases,"scan_$(Int(d))mW"))
    end
    front=frontier(output)
    open(joinpath(OUT,"pareto.csv"),"w") do io
        println(io,join(CSV_COLUMNS,','))
        foreach(x->println(io,join(x.row,',')),front)
    end
    serialize(joinpath(OUT,"pareto.jls"),front)
    println("Pareto points: ",length(front))
end
if abspath(PROGRAM_FILE)==@__FILE__
    main()
end
