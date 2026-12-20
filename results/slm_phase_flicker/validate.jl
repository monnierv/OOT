include("run.jl")
a=deserialize(joinpath(@__DIR__,"field_grid.jls"))
r0,_,_=center(a)
init=initial_cloud()
p,dp=zeros(NOPT),zeros(3,NOPT)
buffer=zeros(size(a,1))
rows=Tuple[]
for amp in (.0,.0035π,.044,.077,.176), it in (41,631,1751,2881,4391)
    r=r0.+(it==41 ? Z : Tuple(init[it%100+1][1:3]))
    function hf(x,trap)
        optics!(p,dp,x,it,amp)
        OOT.transverse_hamiltonians(trap.pairs,RESP,x,OOT.has_tensor(trap);optical_moments=i->moments(x,i,p))
    end
    h=hf(r,cfg.trap)
    prep=(h,map(m->eigen(Hermitian(m)),h),OOT.stark_derivatives(r,cfg.trap;hamiltonians=hf))
    v=(.01,-.02,.01)
    direct=first(rates(r,v,prep))/MASS
    query!(buffer,a,r)
    optics!(p,dp,r,it,amp)
    approximate=collect(acceleration(buffer,p,dp,v))
    push!(rows,(amp,TIM[it],norm(direct),norm(approximate-direct)))
end
writedlm(joinpath(@__DIR__,"validation.csv"),reduce(hcat,collect.(rows))',',')
# Re-evaluate the earliest failed grid equilibria using the direct dressed force.
roots=Tuple[]
for i in (8,9,5,6)
    amp=AMPLITUDES[i]
    snapshots=readdlm(joinpath(@__DIR__,"optics_$i.csv"),',')
    failures=findall(iszero,snapshots[:,5])
    samples=isempty(failures) ? [250,500,750] : failures[round.(Int,range(1,length(failures);length=min(3,length(failures))))]
    for index in samples
        it=1+5(index-1)
        function direct_rates(r,v)
            function hf(x,trap)
                optics!(p,dp,x,it,amp)
                OOT.transverse_hamiltonians(trap.pairs,RESP,x,OOT.has_tensor(trap);optical_moments=j->moments(x,j,p))
            end
            h=hf(r,cfg.trap)
            prep=(h,map(m->eigen(Hermitian(m)),h),OOT.stark_derivatives(r,cfg.trap;hamiltonians=hf))
            first(rates(r,v,prep))/MASS
        end
        r=Tuple(all(isfinite,snapshots[index,2:4]) ? snapshots[index,2:4] : r0)
        for trial in 1:12
            F=direct_rates(r,Z)
            norm(F)<.02 && break
            J=hcat([(direct_rates(r.+3e-6.*u,Z)-direct_rates(r.-3e-6.*u,Z))/6e-6 for u in UNIT]...)
            δ=pinv(J)*F
            δ .*= min(1.,60e-6/max(norm(δ),eps()))
            candidates=[r.-Tuple(scale.*δ) for scale in (1.,.5,.25,0.)]
            r=argmin(x->norm(direct_rates(x,Z)),candidates)
        end
        J=hcat([(direct_rates(r.+3e-6.*u,Z)-direct_rates(r.-3e-6.*u,Z))/6e-6 for u in UNIT]...)
        V=hcat([(direct_rates(r,.001 .*u)-direct_rates(r,-.001 .*u))/.002 for u in UNIT]...)
        λ=maximum(real,eigvals([zeros(3,3) Matrix{Float64}(I,3,3);J V]))
        push!(roots,(amp,TIM[it],snapshots[index,5],norm(direct_rates(r,Z)),λ,norm(r.-r0)*1e6))
    end
end
writedlm(joinpath(@__DIR__,"root_validation.csv"),reduce(hcat,collect.(roots))',',')
