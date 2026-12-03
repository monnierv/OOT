module OpticalPumping

using Random

export Level, G_MINUS, G_PLUS, E_MINUS3, E_MINUS1, E_PLUS1, E_PLUS3,
       E1_TRANSITIONS, PumpBeam, PumpModel, transition_rates, sample_transition,
       simulate_atom, populations_at, GAMMA

const GAMMA = 2π * 183e3   # Spontaneous decay rate (s⁻¹)
@enum Level G_MINUS G_PLUS E_MINUS3 E_MINUS1 E_PLUS1 E_PLUS3
const LEVELS = instances(Level)

# Condon–Shortley convention for coupling F=1/2 and a rank-1 photon to
# F'=3/2. All six amplitudes are positive for this maximum-F multiplet.
const E1_TRANSITIONS = (
    (ground=G_MINUS, excited=E_MINUS3, q=-1, amplitude=1.0),
    (ground=G_MINUS, excited=E_MINUS1, q= 0, amplitude=sqrt(2/3)),
    (ground=G_MINUS, excited=E_PLUS1,  q=+1, amplitude=sqrt(1/3)),
    (ground=G_PLUS,  excited=E_MINUS1, q=-1, amplitude=sqrt(1/3)),
    (ground=G_PLUS,  excited=E_PLUS1,  q= 0, amplitude=sqrt(2/3)),
    (ground=G_PLUS,  excited=E_PLUS3,  q=+1, amplitude=1.0),
)

"""A beam specified by I/I_sat, angular detuning (rad/s), and σ⁻, π, σ⁺ intensity fractions."""
struct PumpBeam
    saturation::Float64
    detuning::Float64
    polarization::NTuple{3,Float64}

    function PumpBeam(; saturation, detuning=0.0, polarization)
        s, delta = Float64(saturation), Float64(detuning)
        p = map(Float64, Tuple(polarization))
        isfinite(s) && s >= 0 && isfinite(delta) ||
            throw(ArgumentError("saturation must be finite and nonnegative, and detuning finite"))
        length(p) == 3 && all(x -> isfinite(x) && x >= 0, p) && isapprox(sum(p),1; atol=1e-12) ||
            throw(ArgumentError("polarization requires three nonnegative fractions summing to one"))
        return new(s, delta, p ./ sum(p))
    end
end

const Channel = NamedTuple{(:destination,:kind,:q,:rate,:beam),Tuple{Level,Symbol,Int,Float64,Int}}

struct PumpModel
    channels::NTuple{6,Vector{Channel}}
end

"""
Precompute the transition channels for static incoherent beams. Each driven
transition has the same absorption and stimulated-emission rate,
Γ s |CG|² p_q / [2(1 + (2Δ/Γ)²)]. Excited-state occupation and competition
with stimulated and spontaneous emission produce saturation dynamically.
Set `stimulated_emission=false` to omit the induced decay channels.
"""
function PumpModel(beams; stimulated_emission::Bool=true)
    channels = ntuple(_ -> Channel[], 6)
    beam_list = Tuple(beams)
    for line in E1_TRANSITIONS
        g,e,q = line.ground,line.excited,line.q
        strength = abs2(line.amplitude)
        for (index, beam) in enumerate(beam_list)
            driven = (GAMMA/2) * beam.saturation * beam.polarization[q+2] * strength /
                     (1 + (2beam.detuning/GAMMA)^2)
            if driven > 0
                push!(channels[Int(g)+1], (; destination=e,kind=:absorption,q,rate=driven,beam=index))
                if stimulated_emission
                    push!(channels[Int(e)+1], (; destination=g,kind=:stimulated,q,rate=driven,beam=index))
                end
            end
        end
        push!(channels[Int(e)+1], (; destination=g,kind=:spontaneous,q,rate=GAMMA*strength,beam=0))
    end
    return PumpModel(channels)
end

transition_rates(model::PumpModel, state::Level) = model.channels[Int(state)+1]

"""Draw a waiting time (s) and a transition. Beam index 0 denotes spontaneous
decay. The q label is for the absorbed or emitted photon. Return nothing
if the current state has no outgoing events.
"""
function sample_transition(rng::AbstractRNG, model::PumpModel, state::Level)
    channels = transition_rates(model,state)
    total = sum(c -> c.rate, channels; init=0.0)
    iszero(total) && return nothing
    wait = randexp(rng)/total
    target = rand(rng)*total
    for channel in channels
        target -= channel.rate
        target < 0 && return (; wait,channel...)
    end
    return (; wait,last(channels)...)
end

"""
Simulate one atom for duration seconds with exact event times for the static
rates. Histories start at t=0. For a supplied pumping_target (a collection
of levels), pumping_time is the first arrival, or nothing if not reached.
The scattering count counts spontaneous photons.
"""
function simulate_atom(model::PumpModel, initial::Level, duration::Real;
                       rng::AbstractRNG=Random.default_rng(), pumping_target=())
    isfinite(duration) && duration >= 0 || throw(ArgumentError("duration must be finite and nonnegative"))
    times = [0.0]
    states = [initial]
    events = Symbol[]
    absorption = stimulated = spontaneous = 0
    pumping_time = initial in pumping_target ? 0.0 : nothing
    time, state = 0.0, initial
    while time < duration
        event = sample_transition(rng,model,state)
        isnothing(event) && break
        next_time = time + event.wait
        next_time > duration && break
        time, state = next_time,event.destination
        push!(times,time)
        push!(states,state)
        push!(events,event.kind)
        absorption += event.kind === :absorption
        stimulated += event.kind === :stimulated
        spontaneous += event.kind === :spontaneous
        if isnothing(pumping_time) && state in pumping_target
            pumping_time = time
        end
    end
    return (; times,states,events,final_state=state,duration=Float64(duration),
            absorption,stimulated,spontaneous,scattering_count=spontaneous,pumping_time)
end

"""Count the six state populations at time t from already simulated histories."""
function populations_at(histories,t)
    counts = zeros(Int,6)
    for history in histories
        0 <= t <= history.duration || throw(ArgumentError("time is outside a history"))
        state = history.states[searchsortedlast(history.times,t)]
        counts[Int(state)+1] += 1
    end
    return NamedTuple{Tuple(Symbol.(string.(LEVELS)))}(Tuple(counts))
end

end # module OpticalPumping
