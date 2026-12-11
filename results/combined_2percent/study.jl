include("../vertical_compensation/trajectories.jl")
const RESULTS=@__DIR__
const EPSILON=.02
const SETTINGS=(
    (;name="d206",a=.5,d=206.,b=-450.,waist=120e-6,geometry=:combined),
    (;name="d309",a=2.,d=309.,b=-710.,waist=120e-6,geometry=:combined),
    (;name="d412",a=2.,d=412.,b=-930.,waist=120e-6,geometry=:combined),
)

function exact_stationary()
    rows=NamedTuple[]
    for s in SETTINGS
        base=setup(s.a,s.b;s.d,s.waist,aux=false)
        c=imbalance_config(base,EPSILON,s.b)
        outer=[prepared_point(base,r) for r in POSITIONS]
        origin=prepared_point(base,(0.,0.,0.))
        q=measure(c,s.d,s.a,s.b,EPSILON,outer,origin,evaluate(base,origin).sc[3];full=true)
        push!(rows,q)
        println(s.name," ",q.row); flush(stdout)
    end
    open(joinpath(RESULTS,"stationary.csv"),"w") do io
        println(io,join((COLUMNS...,"x_um","y_um","z_um",
             ("mode$(i)_$(part)_per_s" for part in ("real","imag") for i in 1:6)...),','))
        for q in rows
            coords=q.row[6]==1 ? 1e6.*q.r : (NaN,NaN,NaN)
            modes=isnothing(q.m) ? fill(ComplexF64(NaN,NaN),6) : q.m.modes
            println(io,join((q.row...,coords...,real.(modes)...,imag.(modes)...),','))
        end
    end
    serialize(joinpath(RESULTS,"stationary.jls"),rows)
end

if abspath(PROGRAM_FILE)==@__FILE__
    isfile(joinpath(RESULTS,"stationary.jls")) || exact_stationary()
    paths=String[]
    for s in SETTINGS,test in (:capture,:retention)
        path=run_trajectory(s,test;outdir=RESULTS,gravity=GRAVITY,imbalance=EPSILON)
        push!(paths,path)
        summary(paths;outdir=RESULTS)
        success(`python3 $(joinpath(RESULTS,"..","continuous_combined","plot.py")) --root $RESULTS --runs-only`) ||
            @warn "Could not refresh trajectory figures"
    end
end
