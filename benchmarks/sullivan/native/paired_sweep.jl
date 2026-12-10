include("sweep.jl")

function paired_sweep(; positions=eachindex(DURATIONS))
    for i in positions
        # The fastest two on-times share the same averaged generator.
        i==2 && 1 in positions && continue
        for auxiliary in (true,false)
            run(DURATIONS[i];atoms=20,auxiliary)
        end
    end
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    paired_sweep(;positions=isempty(ARGS) ? eachindex(DURATIONS) : parse.(Int,ARGS))
end
