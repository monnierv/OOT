include("run.jl")

const SWITCH_KEYS=(.1,1.,10.,100.,1000.,2000.,5000.,10000.,20000.,50000.,100000.)
const DURATIONS=map(x->x/Γs,SWITCH_KEYS)

function sweep(;atoms=100,duration=.01,positions=1:12)
    # Run the representative short, mid-range and slow-switch cases first.
    order=(0.,DURATIONS[5],DURATIONS[9],DURATIONS[11],DURATIONS[1],
              DURATIONS[3],DURATIONS[2],DURATIONS[4],DURATIONS[6],
              DURATIONS[7],DURATIONS[8],DURATIONS[10])
    for k in positions
        # The averaged generator is independent of the switch interval.
        k==7 && 5 in positions && continue
        τ=order[k]
        run(τ;atoms,duration)
    end
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    atoms=isempty(ARGS) ? 100 : parse(Int,ARGS[1])
    duration=length(ARGS)>1 ? parse(Float64,ARGS[2]) : .01
    positions=length(ARGS)>2 ? parse.(Int,ARGS[3:end]) : (1:12)
    sweep(;atoms,duration,positions)
end
