include("analyze.jl")

function burst_path(s,test;seed=19284,n=100)
    joinpath(@__DIR__,"$(test)_$(s.name)_$(n)_$(seed).jls")
end

function finalists(settings)
    rankings=map(settings) do s
        capture=analyze(burst_path(s,:capture))
        retention=analyze(burst_path(s,:retention))
        # Prioritize tight instantaneous occupation along with sustained retention.
        tight_capture=capture[7]
        sustained_retention=retention[14]
        sustained_capture=capture[11]
        score=(sqrt(tight_capture*sustained_retention),sustained_capture,tight_capture+sustained_retention,capture[6])
        (;s,score)
    end
    sort!(rankings;by=r->r.score,rev=true)
    results=[r.s for r in rankings[1:min(2,length(rankings))]]
    println("Selected for continuous loading: ",getproperty.(results,:name)); flush(stdout)
    return results
end

if abspath(PROGRAM_FILE)==@__FILE__
    settings=filter(s->startswith(s.name,"p") && s.name!="previous_combined",cases())
    for s in settings,test in (:capture,:retention)
        isfile(burst_path(s,test)) || error("missing baseline: "*basename(burst_path(s,test)))
    end
    best=finalists(settings)
    for s in best
        # Absolute birth times are 4 ms apart. Independence permits simulating
        # in age coordinates and shifting each trajectory to its injection time.
        analyze(run_trajectory(s,:loading;n=100,duration=.4,seed=19312))
    end
    for seed in (19462,20503),test in (:capture,:retention)
        analyze(run_trajectory(first(best),test;n=1000,duration=.2,seed))
    end
    files=filter(p->occursin(r"^(capture|retention|loading)_.*\.jls$",basename(p)),readdir(@__DIR__;join=true))
    summary(files)
end
