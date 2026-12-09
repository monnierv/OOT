# The same non-Hermitian no-jump evolution and recoil-channel sampling as
# OOT.sample_quantum_jump, specialized to the broad-line three-state block.
# Remove the common 399 nm spontaneous decay analytically.
@inline tuple_inner(a,b)=sum(conj(a[i])*b[i] for i in 1:3)
@inline tuple_norm2(a)=sum(abs2,a)
@inline function multiply(A, v)
    return ntuple(i->A[i][1]*v[1]+A[i][2]*v[2]+A[i][3]*v[3],Val(3))
end

function exponential_action(A,psi,t,scale)
    slices=max(1,ceil(Int,scale*t/1.5))
    dt=t/slices
    u=psi
    for _ in 1:slices
        term=u
        out=u
        for i in 1:30
            term=(dt/i).*multiply(A,term)
            out=out.+term
            maximum(abs,term)<2e-15 && break
        end
        u=out
    end
    return u
end

function three_state_jump(rng,H,induced,aux,psi,duration)
    initial=Tuple(psi)::NTuple{3,ComplexF64}
    channels=(induced...,aux...)
    loss=ntuple(Val(3)) do i
        ntuple(Val(3)) do j
            sum(conj(L[i])*L[j] for L in channels)
        end
    end
    center=real(tr(H))/3
    A=ntuple(i->ntuple(j->-im*(H[i,j]-(i==j)*center)-loss[i][j]/2,Val(3)),Val(3))
    scale=maximum(row->sum(abs,row),A)
    base=Shared.Γ
    log_threshold=log(rand(rng))
    upper=min(duration,-log_threshold/base)
    initial_rate=base+real(tuple_inner(initial,multiply(loss,initial)))
    time=min(upper,-log_threshold/initial_rate)
    lo=0.
    hi=upper
    φ=initial
    for iteration in 1:60
        φ=exponential_action(A,initial,time,scale)
        n=tuple_norm2(φ)
        delta=log(n)-base*time-log_threshold
        if delta>=0 && time==duration
            before=collect(φ./sqrt(n))
            return duration,before,0,before
        end
        abs(delta)<1e-11 && break
        if delta>0
            lo=time
        else
            hi=time
        end
        rate=base+real(tuple_inner(φ,multiply(loss,φ)))/n
        candidate=time+delta/rate
        time = delta>0 && hi==duration && candidate>=hi ? hi :
               lo<candidate<hi ? candidate : (lo+hi)/2
    end
    before=collect(φ./sqrt(tuple_norm2(φ)))
    rates=map(L->abs2(L[1]*before[1]+L[2]*before[2]+L[3]*before[3]),
              (induced...,Shared.SPONTANEOUS...,aux...))
    j=choose(rng,rates,sum(rates))
    return time,Shared.GROUND,j,before
end
