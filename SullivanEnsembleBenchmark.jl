include("OOT.jl")
include("SullivanFieldBenchmark.jl")

module SullivanEnsembleBenchmark

using CairoMakie, LinearAlgebra, Printf, Random, Serialization, Statistics
import ..OOT, ..SullivanFieldBenchmark as Field

const MASS = 174*1.66053906660e-27
const KB = OOT.k_B
const HBAR = Field.HBAR
const Γ = 2π*29.13e6
const K = 2π*100*25068.222
const S = 0.1
const DETUNING = -Γ/2
const COOL_WAIST = .01
const ZERO = (0.,0.,0.)
const GROUND = ComplexF64[1]
const SPIN = (
    ComplexF64[0 1 0; 1 0 1; 0 1 0]/sqrt(2),
    ComplexF64[0 -im 0; im 0 -im; 0 im 0]/sqrt(2),
    ComplexF64[1 0 0; 0 0 0; 0 0 -1])
const SPONTANEOUS = ntuple(i->sqrt(Γ)*reshape(Matrix{ComplexF64}(I,3,3)[i,:],1,3),3)

function transition_spinor(polarization)
    # m = +1, 0, -1 and each J=0→1 Clebsch–Gordan coefficient is one.
    return ComplexF64[dot(OOT.LAB_SPHERICAL[i],polarization) for i in 3:-1:1]
end

function cooling_beams()
    return ntuple(6) do i
        axis = (i+1)÷2
        direction = (isodd(i) ? 1. : -1.) .* OOT.LAB_AXES[axis]
        u = OOT.LAB_AXES[mod1(axis+1,3)]
        v = Field.Physics.cross3(direction,u)
        # The archive rate-code sign is the negative of the Jones
        # helicity in our spherical dipole convention.
        helicity = axis==3 ? 1 : -1
        polarization = (u .+ im*helicity.*v)./sqrt(2)
        (;direction,dipole=transition_spinor(polarization))
    end
end

function absorption(beams,positions,dressed,velocity)
    return map(beams,positions) do beam,sqrt_sat
        δ = DETUNING-K*dot(beam.direction,velocity)
        amplitudes = dressed.vectors'*beam.dipole
        dressed.vectors*(sqrt(Γ/2)*sqrt_sat .* amplitudes ./
                 hypot.(1,2 .* (δ .- dressed.values)./Γ))
    end
end

function choose_channels(rng,rates,total)
    p = rand(rng)*total
    for i in eachindex(rates)
        p -= rates[i]
        p<0 && return i
    end
    return findlast(>(0),rates)
end

function dark_jump_channels(opt,r)
    # Eliminate the far-detuned upper singlet. Each row is the coherent
    # excitation amplitude from J=1 into J'=0 for one auxiliary mode.
    return map(opt.modes) do mode
        I = first(Field.Physics.gaussian_at(mode.beam,1,mode.k,r.-mode.center))
        q = transition_spinor(mode.polarization)
        # Since m+q=0, reverse m and apply the J=1⊗1→0 phases.
        row = ComplexF64[q[3],-q[2],q[1]]
        d2 = π * Field.EPS0 * HBAR * Field.C^3 * Field.GAMMA / Field.OMEGA0^3
        rate = 2I*d2/(Field.C*Field.EPS0*HBAR^2) * Field.GAMMA /
               (Field.GAMMA^2+4mode.detuning^2)
        return reshape(sqrt(rate).*row,1,3)
    end
end

function check_restoring_sign(beams,gradient)
    for axis in 1:3
        r = 1e-4 .* OOT.LAB_AXES[axis]
        b = gradient*collect(r)
        H = (Field.LANDE*Field.MU_B/HBAR) .* sum(b[i].*SPIN[i] for i in 1:3)
        A = absorption(beams,ntuple(_->sqrt(S),6),eigen(Hermitian(H)),ZERO)
        rates = map(a->sum(abs2,a),A)
        @assert sum(rates[i]*beams[i].direction[axis] for i in 1:6)<0
    end
end

function mechanical_step(r,p,psi,beams,opt,gradient,rng,h)
    b = isnothing(opt) ? Tuple(gradient*collect(r)) : Field.field(opt,r)
    H = (Field.LANDE*Field.MU_B/HBAR) .* sum(b[i].*SPIN[i] for i in 1:3)
    dressed = eigen(Hermitian(H))
    sqrt_sat = map(beams) do beam
        radial = r .- dot(r,beam.direction).*beam.direction
        sqrt(S)*exp(-sum(abs2,radial)/COOL_WAIST^2)
    end
    auxiliary = isnothing(opt) ? () : Tuple(dark_jump_channels(opt,r))
    remaining = h
    scat = 0
    aux_scat = 0
    while remaining>0
        A = absorption(beams,sqrt_sat,dressed,p./MASS)
        if length(psi)==1
            # The one-dimensional ground block has exact exponential survival.
            rates = map(a->sum(abs2,a),A)
            total = sum(rates)
            dt = min(remaining,randexp(rng)/total)
            r,p = OOT.advance_motion(r,p,ZERO,ZERO,dt,MASS)
            dt==remaining && break
            i = choose_channels(rng,rates,total)
            p = p .+ (HBAR*K).*beams[i].direction
            psi = A[i]./sqrt(rates[i])
        else
            induced = map(a->reshape(conj.(a),1,3),A)
            jumps = (induced...,SPONTANEOUS...,auxiliary...)
            dt,next,index,_ = OOT.sample_quantum_jump(rng,H,jumps,psi,remaining)
            r,p = OOT.advance_motion(r,p,ZERO,ZERO,dt,MASS)
            psi = next
            index==0 && break
            if index<=length(induced)
                p = p .- (HBAR*K).*beams[index].direction
            elseif index<=length(induced)+length(SPONTANEOUS)
                p = p .- (HBAR*K).*OOT.emission_direction(rng,2rand(rng)-1)
                scat += 1
            else
                j = index-length(induced)-length(SPONTANEOUS)
                mode = opt.modes[j]
                momentum = 2π*HBAR/mode.beam.wavelength
                p = p .+ momentum.*(mode.k .- OOT.emission_direction(rng,2rand(rng)-1))
                # The auxiliary J'=0 state decays with equal probabilities
                # to the three J=1 magnetic substates.
                m = rand(rng,1:3)
                psi = ComplexF64[i==m for i in 1:3]
                aux_scat += 1
            end
        end
        remaining -= dt
    end
    return r,p,psi,scat,aux_scat
end

function ensemble(mode,opt,gradient,initial,steps,dt;seed=1701)
    n = length(initial.r)
    beams = cooling_beams()
    check_restoring_sign(beams,gradient)
    R = Array{Float64}(undef,3,steps+1,n)
    V = similar(R)
    scat = zeros(Int,n)
    aux = zeros(Int,n)
    done = Threads.Atomic{Int}(0)
    Threads.@threads for j in 1:n
        r,v = initial.r[j],initial.v[j]
        p,psi = MASS.*v,copy(GROUND)
        R[:,1,j],V[:,1,j] = collect(r),collect(v)
        rng = Xoshiro(seed+j)
        for i in 1:steps
            r,p,psi,k,a = mechanical_step(r,p,psi,beams,mode===:OOT ? opt : nothing,gradient,rng,dt)
            R[:,i+1,j],V[:,i+1,j] = collect(r),collect(p./MASS)
            scat[j] += k
            aux[j] += a
        end
        k = Threads.atomic_add!(done,1)+1
        if k%10==0 || k==n
            println(mode," ",k,"/",n," particles")
            flush(stdout)
        end
    end
    return (;R,V,scat,aux,t=collect(0:steps).*dt,mode)
end

function main(mode; archive_setup=false, output=joinpath(@__DIR__,"figures","sullivan_fig4"))
    n = 100
    dt = 1e-5
    steps = 998
    rng = Xoshiro(17404)
    σr = archive_setup ? 1e-5 : 5e-3
    σv = archive_setup ? sqrt(KB*1e-6/MASS) : 10.
    initial=(r=[Tuple(σr.*randn(rng,3)) for i in 1:n],
             v=[Tuple(σv.*randn(rng,3)) for i in 1:n])
    w = archive_setup ? .001 : .01
    reference = Field.optics(;power=2.,waist=w,displacement=w)
    # The archived ensemble uses a different auxiliary profile. Match its
    # archived central gradient so cloud widths can be compared locally.
    power = archive_setup ? 2*.426/Field.analytical_gradient(reference)[3,3] : 2.
    opt = archive_setup ? Field.optics(;power,waist=w,displacement=w) : reference
    gradient = Field.central_gradient(opt,1e-6)
    mkpath(output)
    result = ensemble(mode,opt,gradient,initial,steps,dt)
    file = joinpath(output,string(mode,archive_setup ? "_archive" : "" ,"_trajectory.jls"))
    serialize(file*".tmp",(;result,σr,σv,w,power,gradient))
    mv(file*".tmp",file;force=true)
end

end

if abspath(PROGRAM_FILE)==(@__FILE__)
    SullivanEnsembleBenchmark.main(Symbol(first(ARGS));archive_setup="archive" in ARGS)
end
