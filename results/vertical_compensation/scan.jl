include("../gravity_frontier/run.jl")

const DIRECTORY=@__DIR__
const IMBALANCES=(0.,.025,.05,.075,.1,.15,.2,.25)
const REFERENCE=((206.,3.,-560.),(309.,2.,-710.),(412.,.5,-860.))
const GRAVITY=(0.,0.,-9.81)
const POSITIONS=[radius*1e-6.*dir for radius in (250.,275.,300.,325.,350.) for dir in DIRECTIONS]

function imbalance_config(c,eps,b)
    beams=map(c.molasses_lasers) do l
        OOT.LaserParams(OOT.resonance+1000b,l.intensity,l.direction,l.polarization;
                        l.axis,l.waist,l.propagation_axis,l.center,l.jones)
    end
    return OOT.with_lasers(c,OOT.vertical_cooling_lasers(beams,GRAVITY,eps))
end
function prepared_point(c,r)
    H=OOT.local_stark_hamiltonians(r,c.trap)
    return (;r,H,dressed=map(h->eigen(Hermitian(h)),H),ds=OOT.stark_derivatives(r,c.trap))
end
function evaluate(c,p,v=(0.,0.,0.))
    s=OOT.dressed_stationary(c,p.r,v,p.H,p.dressed)
    g=c.mass.*OOT.gravity_vector(c)
    total=ntuple(i->s.force[i]+g[i]-OOT.OOTPhysics.HBAR*
        sum(real(tr(ρ*H)) for (ρ,H) in zip(s.densities,p.ds[i])),3)
    (;sc=s.force,total)
end

function measure(c,d,a,b,eps,outer,origin,reference_sc;full=false)
    f(r,v=(0.,0.,0.))=force(c,r,v)
    r,ok=root_near(f,(0.,0.,0.);radius=75e-6)
    m=ok ? mechanics(f,r) : nothing
    k=ok ? eigvals(Symmetric((m.K+m.K')/2)) : fill(NaN,3)
    beta=ok ? eigvals(Symmetric((m.D+m.D')/2)) : fill(NaN,3)
    rate=ok ? maximum(real,m.modes) : NaN
    stable=ok && rate<0 && k[1]>0 && beta[1]>0
    radial=[-dot(evaluate(c,p).total,p.r)/norm(p.r) for p in outer]
    contiguous=NaN
    if ok
        contiguous=0.
        radii=full ? (5.,10.,15.,SHELLS...) : (10.,20.,40.,80.,125.,175.,225.,275.,300.,350.)
        dirs=full ? DIRECTIONS : collect(AXES3) ∪ [.-x for x in AXES3]
        for radius in radii
            all(u->dot(f(r.+radius*1e-6.*u),u)<0,dirs) || break
            contiguous=radius
        end
    end
    center=evaluate(c,origin)
    row=(d,a,b,eps,b-scalar_shift_kHz(c),Int(ok),Int(stable),ok ? 1e6norm(r) : NaN,
         k...,beta...,rate,median(radial),minimum(radial),mean(>(0),radial),contiguous,
         center.sc[3],center.sc[3]-reference_sc,center.total[3])
    return (;row,r,m)
end
const COLUMNS=("displaced_mW","angled_mW","bare_kHz","imbalance","effective_kHz",
    "resolved","stable","sag_um","k1","k2","k3","beta1","beta2","beta3","max_rate",
    "outer_median_N","outer_min_N","outer_fraction","contiguous_um","sc_origin_z_N",
    "bias_origin_z_N","total_origin_z_N")
function save_scan(rows,name)
    open(joinpath(DIRECTORY,name*".csv"),"w") do io
        println(io,join(COLUMNS,','))
        foreach(q->println(io,join(q.row,',')),rows)
    end
    serialize(joinpath(DIRECTORY,name*".jls"),rows)
end

function initial()
    results=NamedTuple[]
    for (d,a,b) in REFERENCE
        base=setup(a,b;d,aux=false)
        outer=[prepared_point(base,r) for r in POSITIONS]
        origin=prepared_point(base,(0.,0.,0.))
        ref=evaluate(base,origin).sc[3]
        cases=collect(0.:.01:.25)
        rows=Vector{NamedTuple}(undef,length(cases))
        roots=similar(rows,Vector{NTuple{3,Float64}})
        Threads.@threads for i in eachindex(cases)
            eps=cases[i]
            c=imbalance_config(base,eps,b)
            q=measure(c,d,a,b,eps,outer,origin,ref;full=true)
            rows[i]=q
            roots[i]=q.row[6]==1 ? secondary_roots(c,q.r) : NTuple{3,Float64}[]
        end
        append!(results,rows)
        save_scan(results,"initial")
        open(joinpath(DIRECTORY,"vertical_$(Int(d)).csv"),"w") do io
            println(io,"imbalance,z_um,baseline_sc_N,sc_N,bias_N,total_N")
            for z in -350.:5.:350.
                p=prepared_point(base,(0.,0.,z*1e-6))
                sc=evaluate(base,p).sc[3]
                for eps in cases
                    value=evaluate(imbalance_config(base,eps,b),p)
                    println(io,join((eps,z,sc,value.sc[3],value.sc[3]-sc,value.total[3]),','))
                end
            end
        end
        open(joinpath(DIRECTORY,"secondary_$(Int(d)).csv"),"w") do io
            println(io,"imbalance,count,x_um,y_um,z_um")
            for (eps,sites) in zip(cases,roots)
                isempty(sites) && println(io,join((eps,0,NaN,NaN,NaN),','))
                foreach(r->println(io,join((eps,length(sites),1e6.*r...),',')),sites)
            end
        end
        println("Completed reference ",d," mW"); flush(stdout)
    end
end
if abspath(PROGRAM_FILE)==@__FILE__
    initial()
end
