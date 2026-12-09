using Random, Statistics, LinearAlgebra, DelimitedFiles

const M = 171*1.67e-27
const KB = 1.38e-23
const H = 1.054e-34
const K = 2π/399e-9
const KS = 2π/1077e-9
const GAMMA = 1.76e8
const GS = 3e7
const W = .001
const DIRECTION = ((1.,0.,0.),(-1.,0.,0.),(0.,1.,0.),(0.,-1.,0.),(0.,0.,1.),(0.,0.,-1.))
const FRAMES = ntuple(4) do i
    sp,cp=sincospi((i-1)/2)
    s=sqrt(.5)
    ((s*cp,-s*sp,s),(sp,cp,0.),(-s*cp,s*sp,s))
end

function quad(r,i)
    u,y,k = FRAMES[i]
    x = dot(u,r)/W
    y = dot(y,r)/W
    env = exp(-2*(x*x+y*y))
    # In angular shift units, with the archive's g and magnetic moment cancelled.
    return (GS*50/(2*10)*x*env).*k, (1+x*x)*env
end

function rates(v,s,st,b)
    bnorm=sqrt(sum(abs2,b))
    bhat=bnorm==0 ? (1.,0.,0.) : b./bnorm
    x=bnorm/GAMMA
    ntuple(6) do i
        axis=(i+1)÷2
        sign=isodd(i) ? 1. : -1.
        projection=sign*bhat[axis]*(axis==3 ? -1. : 1.)
        d=-.5-sign*K*v[axis]/GAMMA
        plus=(1+projection)^2/4
        minus=(1-projection)^2/4
        pi=(1-projection^2)/2
        s[axis]*GAMMA/2*(plus/(1+st+4*(d+x)^2)+pi/(1+st+4d*d)+minus/(1+st+4*(d-x)^2))
    end
end

function configuration(r,v,phase,motgrad)
    r2=map(abs2,r)
    s=ntuple(i->.1*exp(-2*(r2[mod1(i+1,3)]+r2[mod1(i+2,3)])/.01^2),3)
    st=2sum(s)
    if phase == -1
        b=ntuple(i->9.27e-24/H*motgrad*(i==3 ? 1. : -.5)*r[i],3)
        return rates(v,s,st,b),0.
    end
    auxscale=st/(2*(2+st))*GS*50*4/(8*100)
    if phase>0
        b,env=quad(r,phase)
        return rates(v,s,st,b),auxscale*env
    end
    states=ntuple(i->quad(r,i),4)
    if phase == -2
        meanb=ntuple(i->sum(q[1][i] for q in states)/4,3)
        return rates(v,s,st,meanb),auxscale*sum(last,states)/4
    end
    rr=map(q->rates(v,s,st,first(q)),states)
    return ntuple(i->sum(q[i] for q in rr)/4,6),auxscale*sum(last,states)/4
end

@inline function small_poisson(rng,mean)
    stop=exp(-mean)
    u=rand(rng)
    n=0
    while u>stop
        u*=rand(rng)
        n+=1
    end
    return n
end

function step(r,v,phase,dt,rng,mass,motgrad,aux,discrete)
    rr,a=configuration(r,v,phase,motgrad)
    n=map(x->small_poisson(rng,x*dt),rr)
    recoil=H*K/mass
    sigma=recoil*sqrt(sum(n)/3)
    auxsigma=aux ? H*KS/mass*sqrt(2a*dt/3) : 0.
    # Preserve the two independent kick draws in all variants.
    noise=ntuple(i->randn(rng),3)
    auxiliary=ntuple(i->randn(rng),3)
    if discrete
        kick=zeros(3)
        for _ in 1:sum(n)
            z=2rand(rng)-1
            s,c=sincospi(2rand(rng))
            radial=sqrt(1-z*z)
            kick .+= (radial*c,radial*s,z)
        end
        noise=Tuple(kick)
        sigma=recoil
    end
    v=ntuple(i->v[i]+recoil*(n[2i-1]-n[2i])+sigma*noise[i]+auxsigma*auxiliary[i],3)
    return r .+ dt.*v,v
end

function run(key; atoms=100, records=999, h=1e-7, seed=1021, archive=false,
             mass=M, aux=true, discrete=false, meanfield=false, motgrad=.426)
    R=zeros(records,atoms)
    V=similar(R)
    kept=falses(records,atoms) |> Matrix
    duty=zeros(4,atoms)
    record=1e-5
    tau=key/GS
    nsub=round(Int,record/h)
    @assert isapprox(h*nsub,record)
    Threads.@threads for atom in 1:atoms
        init=Xoshiro(seed+atom)
        rng=Xoshiro(seed+100000+atom)
        r=ntuple(_->W/100*randn(init),3)
        v=ntuple(_->sqrt(KB*1e-6/mass)*randn(init),3)
        alive=true
        for n in 1:records
            t=(n-1)*record
            for sub in 1:nsub
                if key==0 || archive || tau < h || meanfield
                    phase=key==0 ? -1 : archive ? 1+mod(floor(Int,t/tau),4) : meanfield ? -2 : 0
                    r,v=step(r,v,phase,h,rng,mass,motgrad,aux,discrete)
                    phase>0 && (duty[phase,atom]+=h)
                    phase in (0,-2) && (duty[:,atom].+=h/4)
                else
                    # Split every mechanical substep at all switch edges.
                    left=((n-1)*nsub+sub-1)*h
                    right=((n-1)*nsub+sub)*h
                    index=floor(Int,left/tau+1e-10)
                    while left<right-1e-16
                        edge=min(right,(index+1)*tau)
                        phase=1+mod(index,4)
                        dt=edge-left
                        if dt>1e-16
                            r,v=step(r,v,phase,dt,rng,mass,motgrad,aux,discrete)
                            duty[phase,atom]+=dt
                        end
                        index+=1
                        left=edge
                    end
                end
                t+=h
                alive &= sum(abs2,r)<W^2
            end
            R[n,atom]=r[3]
            V[n,atom]=v[3]
            kept[n,atom]=alive
        end
    end
    sampT=vec(mean(abs2,V;dims=1)).*mass/KB
    sampR=sqrt.(vec(mean(abs2,R;dims=1)))
    elapsed=collect(1:records).*record
    return (; t=elapsed, T=mean(sampT), semT=std(sampT;corrected=false)/sqrt(atoms), R=mean(sampR),
            semR=std(sampR;corrected=false)/sqrt(atoms), timeT=vec(mean(abs2,V;dims=2)).*mass/KB,
            timeR=sqrt.(vec(mean(abs2,R;dims=2))), survival=vec(mean(kept;dims=2)),
            duty=Tuple(vec(mean(duty;dims=2))./last(elapsed)))
end

function main()
    mode=isempty(ARGS) ? "main" : first(ARGS)
    mode=="main" || mode=="checks" || error("expected main or checks")
    keys=(0.,.1,1.,10.,100.,1000.,2000.,5000.,10000.,20000.,50000.,100000.)
    jobs = mode=="main" ?
        [(archive ? "archive_update" : "resolved",key,(;archive)) for archive in (true,false) for key in keys if archive || key!=0] :
        [("repeat",100.,(;seed=1022)),("repeat",20000.,(;seed=1022)),("repeat",0.,(;seed=1022)),
         ("half_step",100.,(;h=5e-8)),("half_step",20000.,(;h=5e-8)),
         ("fast_explicit",1.,(;h=2.5e-8)),("ensemble_200",100.,(;atoms=200)),
         ("long_20ms",100.,(;records=1999)),("long_20ms",100000.,(;records=1999)),
         ("mean_field",100.,(;meanfield=true)),("no_aux_recoil",100.,(;aux=false)),
         ("discrete_recoil",100.,(;discrete=true)),("mass_174",100.,(;mass=174*1.66053906660e-27))]
    open(joinpath(get(ENV,"SULLIVAN_ENSEMBLE_OUTPUT",@__DIR__),mode*"_summary.csv"),"w") do summary
        println(summary,"variant,switch_key,T_K,T_sem_K,R_m,R_sem_m,final_T_K,final_rms_z_m,survival,duty1,duty2,duty3,duty4")
        open(joinpath(get(ENV,"SULLIVAN_ENSEMBLE_OUTPUT",@__DIR__),mode*"_time.csv"),"w") do time
            println(time,"variant,switch_key,elapsed_s,T_K,rms_z_m,survival")
            for (variant,key,options) in jobs
                result=run(key;options...)
                row=(variant,key,result.T,result.semT,result.R,result.semR,last(result.timeT),
                     last(result.timeR),last(result.survival),result.duty...)
                println(summary,join(row,','))
                for (t,T,R,s) in zip(result.t,result.timeT,result.timeR,result.survival)
                    println(time,join((variant,key,t,T,R,s),','))
                end
                flush(summary)
                flush(time)
                println(join(row,','))
            end
        end
    end
end

abspath(PROGRAM_FILE)==(@__FILE__) && main()
