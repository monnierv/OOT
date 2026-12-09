# Short, separately identified comparison with the transverse OOT event primitives.
include(joinpath(@__DIR__,"..","..","..","SullivanEnsembleBenchmark.jl"))
using Random, LinearAlgebra, Serialization, Statistics
import .SullivanEnsembleBenchmark as Shared
const Field=Shared.Field

struct ActiveQuad{T}
    modes::T
    recoil::Bool
end
Field.field(opt::ActiveQuad,r)=foldl((b,m)->b .+ Field.mode_field(m,r),opt.modes;init=Shared.ZERO)
Shared.dark_jump_channels(opt::ActiveQuad,r)=opt.recoil ?
    Shared.dark_jump_channels((;opt.modes),r) : ()

function comparison(;n=10,duration=.001,dt=1e-6,τ=1/30000)
    gradient=diagm([-.213,-.213,.426])
    base=Field.optics(;power=2.,waist=.001,displacement=.001)
    power=2*.426/abs(Field.analytical_gradient(base)[3,3])
    full=Field.optics(;power=power,waist=.001,displacement=.001)
    # The active quad receives the entire instantaneous power budget.
    opt=Field.optics(;power=4power,waist=.001,displacement=.001)
    beams=Shared.cooling_beams()
    Shared.check_restoring_sign(beams,gradient)
    open(joinpath(@__DIR__,"shared_dynamics.csv"),"w") do io
        println(io,"model,n,duration_s,T_K,T_sem_K,R_m,R_sem_m,cooling_events_per_atom,auxiliary_events_per_atom")
        for (name,switched,recoil) in (("mot",false,false),("switched_no_aux_recoil",true,false),
                                      ("switched_with_aux_recoil",true,true))
            modes=ntuple(q->ActiveQuad(opt.modes[4q-3:4q],recoil),4)
            T=zeros(n); R=zeros(n); scattering=zeros(n,2)
            steps=round(Int,duration/dt)
            Threads.@threads for j in 1:n
                rng=Xoshiro(214+j)
                r=Tuple(1e-5.*randn(rng,3))
                p=Tuple(sqrt(Shared.MASS*Shared.KB*1e-6).*randn(rng,3))
                psi=copy(Shared.GROUND)
                for i in 1:steps
                    t=(i-1)*dt
                    endstep=i*dt
                    q=floor(Int,t/τ+1e-10)
                    while t<endstep-1e-16
                        stop=switched ? min(endstep,(q+1)*τ) : endstep
                        active=switched ? modes[mod1(q+1,4)] : nothing
                        r,p,psi,c,a=Shared.mechanical_step(r,p,psi,beams,active,gradient,rng,stop-t)
                        scattering[j,1]+=c
                        scattering[j,2]+=a
                        q+=1
                        t=stop
                    end
                    T[j]+=p[3]^2/(Shared.MASS*Shared.KB)/steps
                    R[j]+=r[3]^2/steps
                end
            end
            R=sqrt.(R)
            println(io,join((name,n,duration,mean(T),std(T)/sqrt(n),mean(R),std(R)/sqrt(n),
                             mean(scattering[:,1]),mean(scattering[:,2])),','))
            flush(io)
        end
    end
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    comparison()
end
