# julia --project=@OOT -t auto benchmarks/thread_scaling.jl
using Random, Statistics, LinearAlgebra
include(joinpath(@__DIR__, "..", "OOT.jl"))
using .OOT

function benchmark()
    BLAS.set_num_threads(1)
    println("Julia ", VERSION, ", threads ", Threads.nthreads())
    config = initialize_oot(;geometry=:transverse, atom_count=120, total_steps=200)
    times = (Float64[], Float64[])
    for i in 0:5
        for parallel in (iseven(i) ? (false,true) : (true,false))
            GC.gc()
            rng = Xoshiro(42)
            t = @elapsed result = simulate(config; rng, parallel)
            @assert length(result.trajectories) == config.atom_count
            @assert all(path -> all(isfinite,last(path)), result.trajectories)
            println((;i,parallel,t))
            i > 0 && push!(times[1+parallel],t)
        end
    end
    serial, threaded = median.(times)
    println((;serial,threaded,speedup=serial/threaded))
end
benchmark()
