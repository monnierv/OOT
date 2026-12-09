include("run.jl")

function check()
    rng=Xoshiro(21177)
    largest_time=0.
    largest_state=0.
    jumps=0
    for i in 1:300
        X=randn(rng,ComplexF64,3,3)
        H=(X+X')*Shared.Γ*(i<=250 ? .1 : 2.)
        psi=normalize(randn(rng,ComplexF64,3))
        induced=ntuple(_->.15sqrt(Shared.Γ)*randn(rng,ComplexF64,1,3),6)
        aux=ntuple(_->.1sqrt(Shared.Γ)*randn(rng,ComplexF64,1,3),4)
        duration=exp(rand(rng)*4-2)/Shared.Γ
        first,_,jf,pf=three_state_jump(Xoshiro(i),H,induced,aux,psi,duration)
        second,_,js,ps=Engine.sample_quantum_jump(Xoshiro(i),H,(induced...,Shared.SPONTANEOUS...,aux...),psi,duration)
        @assert jf==js
        @assert isapprox(first,second;atol=duration*2.0^-24)
        @assert abs(dot(pf,ps))>=1-1e-11
        largest_time=max(largest_time,abs(first-second))
        largest_state=max(largest_state,1-abs(dot(pf,ps)))
        jumps+=jf!=0
    end
    beams=Shared.cooling_beams()
    X=randn(rng,ComplexF64,3,3)
    dressed=eigen(Hermitian((X+X')*Shared.Γ))
    v=Tuple(randn(rng,3))
    intensity=ntuple(_->sqrt(.1),6)
    reference=Shared.absorption(beams,intensity,dressed,v)
    cached=map((b,s)->absorption(cooling_channel(b,dressed,s),v),beams,intensity)
    amp_error=maximum(norm(collect(a)-b)/norm(b) for (a,b) in zip(cached,reference))
    @assert amp_error<1e-13
    open(joinpath(@__DIR__,"jump_check.txt"),"w") do io
        println(io,"300 matched-seed tests, ",jumps," events. All selected channels agree.")
        println(io,"Maximum jump time difference, s: ",largest_time)
        println(io,"Maximum spinor overlap defect: ",largest_state)
        println(io,"Cached cooling amplitudes versus shared operator, max relative: ",amp_error)
    end
end
check()
