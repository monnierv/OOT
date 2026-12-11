include("scan.jl")
# Direct slices compare different optical powers at fixed central scalar detuning.
points=[(a,d,scalar_shift_kHz(setup(a,-500.;d,aux=false))+effective)
        for d in DISPLACED for a in (2.,6.) for effective in (-200.,-130.,-80.)]
rows=Vector{NamedTuple}(undef,length(points))
Threads.@threads for i in eachindex(points)
    rows[i]=evaluate_case(points[i])
end
open(joinpath(OUT,"matched_center_checkpoints.csv"),"w") do io
    println(io,join(CSV_COLUMNS,','))
    foreach(x->println(io,join(x.row,',')),rows)
end
