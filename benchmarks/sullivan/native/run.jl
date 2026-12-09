# Sullivan atom and geometry adapter for the OOT state-resolved event model.
include(joinpath(@__DIR__,"..","..","..","SullivanEnsembleBenchmark.jl"))
using LinearAlgebra, Statistics, Random, DelimitedFiles, Printf
import .SullivanEnsembleBenchmark as Shared
const Field=Shared.Field
const Engine=Shared.OOT
const Physics=Field.Physics
const Z=Shared.ZERO
const Γs=Field.GAMMA
const KS=Field.OMEGA0/Field.C
const SPIN=Shared.SPIN
const QUAD=ntuple(i->ntuple(j->(SPIN[i]*SPIN[j]+SPIN[j]*SPIN[i])/2,3),3)
const OPTICAL_SCALE=-1/(2Field.C*Field.EPS0*Field.HBAR)

const ATOM=Field.Atom.build_atom("Yb-174",0,
    [Field.Atom.AtomicManifold(1,"6s² ¹S₀",0,0,0,0.,0.,0.),
     Field.Atom.AtomicManifold(2,"6s6p ¹P₁",0,1,2,Field.LANDE,0.,0.),
     Field.Atom.AtomicManifold(3,"6s7s ¹S₀",0,0,0,0.,0.,0.)],
    [Field.Atom.AtomicLine(1,1,2,Field.C*Shared.K,Shared.Γ,1.),
     Field.Atom.AtomicLine(2,2,3,Field.OMEGA0,Γs,1.)];mass_kg=Shared.MASS)
const RESPONSE=ntuple(i->Field.Polarizability.polarizability_model(i,2(i-1);atom=ATOM),2)

function prepared_mode(mode)
    α=map(m->Field.Polarizability.polarizabilities(m,1e9*mode.beam.wavelength;exclusion_hz=0.),RESPONSE)
    ε=mode.polarization
    spin=real.((im/2).*Physics.cross3(conj.(ε),ε))
    projection=Shared.transition_spinor(ε)
    row=reshape(ComplexF64[projection[3],-projection[2],projection[1]],1,3)
    d2=π*Field.EPS0*Field.HBAR*Field.C^3*Γs/Field.OMEGA0^3
    rate=2d2/(Field.C*Field.EPS0*Field.HBAR^2)*Γs/(Γs^2+4mode.detuning^2)
    e=α[2]
    He=Matrix{ComplexF64}(I,3,3).*(OPTICAL_SCALE*e.scalar)
    for i in 1:3
        He .+= e.vector*Physics.vector_stark_scale(1)/Field.HBAR*spin[i].*SPIN[i]
        for j in 1:3
            q=real(conj(ε[i])*ε[j])-(i==j)/3
            He .+= (3OPTICAL_SCALE*e.tensor*q).*QUAD[i][j]
        end
    end
    return (;mode,α,ground=OPTICAL_SCALE*α[1].scalar,excited=He,
             recoil=2π*Field.HBAR/mode.beam.wavelength,jump=sqrt(rate).*row)
end

function profile(modes,r;duty=1.)
    H=zeros(ComplexF64,3,3)
    derivatives=ntuple(_->zeros(ComplexF64,3,3),3)
    g=0.
    dg=Z
    channels=map(modes) do m
        beam=m.mode
        I,dI=Physics.gaussian_at(beam.beam,1,beam.k,r.-beam.center)
        I*=duty
        dI=I.*dI
        H .+= I.*m.excited
        g += I*m.ground
        dg = dg .+ m.ground.*dI
        for j in 1:3
            derivatives[j] .+= dI[j].*m.excited
        end
        return sqrt(I).*m.jump
    end
    return (;H,g,derivatives,dg,channels,modes)
end

function mot_profile(gradient,r)
    scale=Field.LANDE*Field.MU_B/Field.HBAR
    derivatives=ntuple(j->scale*gradient[j].*SPIN[j],3)
    return (;H=sum(r[i].*derivatives[i] for i in 1:3),g=0.,derivatives,dg=Z,channels=(),modes=())
end

struct CoolingChannel
    direction::NTuple{3,Float64}
    detuning::NTuple{3,Float64}
    dipole::NTuple{3,ComplexF64}
    vectors::NTuple{3,NTuple{3,ComplexF64}}
end

function cooling_channel(beam,dressed,intensity)
    scale=sqrt(Shared.Γ/2)*intensity
    dipole=Tuple(scale.*(dressed.vectors'*beam.dipole))
    detuning=Tuple(2 .* (Shared.DETUNING .- dressed.values) ./ Shared.Γ)
    vectors=ntuple(i->Tuple(dressed.vectors[i,:]),3)
    return CoolingChannel(beam.direction,detuning,dipole,vectors)
end

function absorption(c::CoolingChannel,v)
    doppler=2Shared.K/Shared.Γ*dot(c.direction,v)
    weight=ntuple(i->c.dipole[i]/hypot(1.,c.detuning[i]-doppler),3)
    return multiply(c.vectors,weight)
end

function local_model(r,beams,quads,gradient,phase)
    profiles=phase>0 ? (profile(quads[phase],r),) :
        phase==0 ? map(q->profile(q,r;duty=.25),quads) : (mot_profile(gradient,r),)
    H=sum(p.H for p in profiles)
    g=sum(p.g for p in profiles)
    derivatives=ntuple(j->sum(p.derivatives[j] for p in profiles),3)
    dg=ntuple(j->sum(p.dg[j] for p in profiles),3)
    channels=tuple((c for p in profiles for c in p.channels)...)
    modes=tuple((m for p in profiles for m in p.modes)...)
    # Average the generators in the rapid-switch limit. Treat each phase's
    # absorption and stimulated-emission operator as a separate channel.
    dressed=map(profiles) do p
        eigen(Hermitian((p.H-p.g*I) .* length(profiles)))
    end
    directions=Tuple(b.direction for _ in profiles for b in beams)
    intensities=map(beams) do b
        sqrt(Shared.S/length(profiles))*exp(-sum(abs2,r.-dot(r,b.direction).*b.direction)/Shared.COOL_WAIST^2)
    end
    cooling=Tuple(cooling_channel(b,p,intensities[i]) for p in dressed for (i,b) in enumerate(beams))
    return (;H,derivatives,dg,channels=map(Tuple,channels),modes,cooling,directions)
end

function force(psi,model)
    return length(psi)==1 ? (-Field.HBAR).*model.dg :
           map(d->-Field.HBAR*real(sum(conj(psi[i])*d[i,j]*psi[j] for i in 1:3,j in 1:3)),model.derivatives)
end

function choose(rng,rates,total)
    threshold=rand(rng)*total
    for i in eachindex(rates)
        threshold-=rates[i]
        threshold<=0 && return i
    end
    return lastindex(rates)
end

include("no_jump.jl")

function evolve(r,p,psi,model,beams,rng,duration;fast=true,auxiliary=true)
    elapsed=0.
    counts=(0,0,0,0)
    excited_time=0.
    while elapsed<duration
        remaining=duration-elapsed
        v=p./Shared.MASS
        A=map(c->absorption(c,v),model.cooling)
        if length(psi)==1
            rates=map(a->sum(abs2,a),A)
            total=sum(rates)
            time=total>0 ? min(remaining,randexp(rng)/total) : remaining
            f=force(psi,model)
            r,p=Engine.advance_motion(r,p,f,f,time,Shared.MASS)
            time==remaining && break
            j=choose(rng,rates,total)
            p=p.+(Field.HBAR*Shared.K).*model.directions[j]
            psi=A[j]./sqrt(rates[j])
            counts=counts.+(1,0,0,0)
        else
            induced=map(a->conj.(a),A)
            aux=auxiliary ? model.channels : ()
            if fast
                time,next,j,before=three_state_jump(rng,model.H,induced,aux,psi,remaining)
            else
                to_row(a)=reshape(collect(a),1,3)
                jumps=(map(to_row,induced)...,Shared.SPONTANEOUS...,map(to_row,aux)...)
                time,next,j,before=Engine.sample_quantum_jump(rng,model.H,jumps,collect(psi),remaining)
            end
            r,p=Engine.advance_motion(r,p,force(psi,model),force(before,model),time,Shared.MASS)
            psi=next
            excited_time+=time
            j==0 && break
            n=length(induced)
            if j<=n
                p=p.-(Field.HBAR*Shared.K).*model.directions[j]
                counts=counts.+(0,1,0,0)
            elseif j<=n+3
                p=p.-(Field.HBAR*Shared.K).*Engine.emission_direction(rng,2rand(rng)-1)
                counts=counts.+(0,0,1,0)
            else
                m=model.modes[j-n-3]
                decay_photon=Field.HBAR*KS
                p=p.+m.recoil.*m.mode.k.-decay_photon.*Engine.emission_direction(rng,2rand(rng)-1)
                # ¹S₀ upper level decays into three equally probable ¹P₁ substates.
                m_return=rand(rng,1:3)
                psi=ComplexF64[i==m_return for i in 1:3]
                counts=counts.+(0,0,0,1)
            end
        end
        elapsed+=time
    end
    return r,p,psi,counts,excited_time
end

function run(τ;atoms=100,duration=.01,step=1e-5,seed=17404,waist=.01,power=2.,
             average=0<τ<1e-7,fast=true,auxiliary=true,output=get(ENV,"SULLIVAN_NATIVE_OUTPUT",@__DIR__))
    physical=Field.optics(;power,waist,displacement=waist)
    illuminated=Field.optics(;power=4power,waist,displacement=waist)
    quads=ntuple(q->Tuple(map(prepared_mode,illuminated.modes[4q-3:4q])),4)
    gradient=Tuple(diag(Field.analytical_gradient(physical)))
    beams=Shared.cooling_beams()
    Shared.check_restoring_sign(beams,diagm(collect(gradient)))
    recording=1e-5
    n=round(Int,duration/recording)
    rax=zeros(n,atoms)
    vax=zeros(n,atoms)
    retention=ones(Bool,n,atoms)
    counts=zeros(Int,4,atoms)
    excited=zeros(atoms)
    clock=zeros(atoms)
    BLAS.set_num_threads(1)
    Threads.@threads for j in 1:atoms
        init=Xoshiro(seed+j)
        rng=Xoshiro(seed+100000+j)
        r=Tuple(1e-5.*randn(init,3))
        p=Tuple(sqrt(Shared.MASS*Shared.KB*1e-6).*randn(init,3))
        psi=copy(Shared.GROUND)
        alive=true
        for i in 1:n
            local t::Float64=(i-1)*recording
            finish=i*recording
            while t<finish-1e-16
                q=τ==0 || average ? 0 : floor(Int,t/τ+1e-9)
                stop=τ==0 || average ? min(t+step,finish) : min(t+step,finish,(q+1)*τ)
                phase=τ==0 ? -1 : average ? 0 : mod(q,4)+1
                model=local_model(r,beams,quads,gradient,phase)
                r,p,psi,k,dwell=evolve(r,p,psi,model,beams,rng,stop-t;fast,auxiliary)
                counts[:,j].+=k
                excited[j]+=dwell
                clock[j]+=stop-t
                alive &= sum(abs2,r)<waist^2
                t=stop
            end
            rax[i,j]=r[3]
            vax[i,j]=p[3]/Shared.MASS
            retention[i,j]=alive
        end
    end
    @assert all(isapprox.(clock,duration;rtol=1e-10))
    @assert all(0 .<= excited .<= duration)
    @assert all(0 .<= counts[1,:].-counts[2,:].-counts[3,:] .<= 1)
    sample_times=collect(1:n).*recording
    T=vec(mean(abs2,vax;dims=1)).*(Shared.MASS/Shared.KB)
    R=sqrt.(vec(mean(abs2,rax;dims=1)))
    id=@sprintf("tau_%0.9g_n%d_t%g_h%g_seed%d_w%g_P%g_%s",τ,atoms,duration,step,seed,waist,power,(average ? "mean" : "resolved") * (fast ? "" : "_generic") * (auxiliary ? "" : "_no_aux"))
    mkpath(output)
    open(joinpath(output,id*".csv"),"w") do io
        println(io,"time_s,T_K,rms_z_m,survival,mean_z_m,centered_rms_z_m")
        for i in eachindex(sample_times)
            println(io,join((sample_times[i],mean(abs2,view(vax,i,:))*Shared.MASS/Shared.KB,
                    sqrt(mean(abs2,view(rax,i,:))),mean(view(retention,i,:)),
                    mean(view(rax,i,:)),std(view(rax,i,:);corrected=false)),','))
        end
    end
    open(joinpath(output,id*"_summary.csv"),"w") do io
        println(io,"tau_s,atoms,duration_s,dt_s,seed,waist_m,power_W,average,Gzz_T_m,T_K,T_sem_K,R_m,R_sem_m,survival,excited_fraction,absorption_Hz,stimulated_Hz,spontaneous_Hz,auxiliary_Hz")
        println(io,join((τ,atoms,duration,step,seed,waist,power,Int(average),gradient[3],mean(T),std(T)/sqrt(atoms),mean(R),std(R)/sqrt(atoms),
                mean(view(retention,n,:)),mean(excited)/duration,vec(mean(counts;dims=2))./duration...),','))
    end
    println(id," T=",1e3mean(T)," mK R=",1e6mean(R)," µm")
    return nothing
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    τ=parse(Float64,ARGS[1])
    atoms=length(ARGS)>1 ? parse(Int,ARGS[2]) : 100
    duration=length(ARGS)>2 ? parse(Float64,ARGS[3]) : .01
    step=length(ARGS)>3 ? parse(Float64,ARGS[4]) : 1e-5
    seed=length(ARGS)>4 ? parse(Int,ARGS[5]) : 17404
    run(τ;atoms,duration,step,seed,average=0<τ<1e-7 && !("explicit" in ARGS))
end
