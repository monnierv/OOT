using LinearAlgebra, Random, Statistics, Serialization, DelimitedFiles
include("../../OOT.jl")
const MASS = OOT.default_mass
const KB = OOT.k_B
const GRAV = (0., 0., -9.81)
const LAMG = 1539.1e-9
const HKG = OOT.HPLANCK / OOT.molasses_wavelength
const IMAGE_WAIST = 1e-3
const PHASE_PERIOD = 3.0782e-3
const PIXEL = 2e-6
const FILL = .93
const LEVELS = 1024
const NA = .045
const PHYS = OOT.OOTPhysics

lerp(a,b,u) = a + (b-a)*clamp(u,0,1)

# The y aperture is separable for this x-only program. Its transmitted
# spectral weight is concentrated near ky=0. Propagate that Gaussian
# analytically and use the hard pupil cutoff for the modulated x direction.
# Pixel gaps are dark. The 1D active-width fraction is sqrt(area fill).
function relay_table(; dx=5e-6,dz=200e-6,pixel_pitch=PIXEL,waist=IMAGE_WAIST,period=PHASE_PERIOD)
    x = range(-6waist,6waist;step=dx)
    z = range(-60e-3,60e-3;step=dz)
    half_pixels = round(Int,7.2waist/pixel_pitch)
    pixels = pixel_pitch.*(-half_pixels:half_pixels)
    width = length(pixels)*pixel_pitch
    limit = floor(Int,width*NA/LAMG)
    f = (-limit:limit)./width
    frac = sqrt(FILL)
    kernel = cis.(-2π.*(f*pixels'))./length(pixels)
    gaussian = exp.(-(pixels./waist).^2)
    phase = 2π/LEVELS .* round.(LEVELS.*mod.(pixels./period,1))
    pupil = frac.*sinc.(f.*(pixel_pitch*frac))
    a = pupil.*(kernel*gaussian)
    b = pupil.*(kernel*(gaussian.*cis.(phase)))
    kz = -2π.*f.^2 ./ (1/LAMG .+ sqrt.(1/LAMG^2 .- f.^2))
    image = cis.(2π.*(x*f'))
    propagate = cis.(kz*z')
    # In the image plane the integrated x power is width*sum(abs2,c)
    # by Parseval. The y amplitude is normalized separately below.
    xpower = width*(sum(abs2,a)+sum(abs2,b))/2
    ypower = waist*sqrt(π/2)
    (;x,z,waist,a=image*(a.*propagate),b=image*(b.*propagate),amplitude=inv(sqrt(2xpower*ypower)))
end

function interpolate(field,x,z,table)
    xs,zs = table.x,table.z
    i,j = searchsortedlast(xs,x),searchsortedlast(zs,z)
    1<=i<length(xs) && 1<=j<length(zs) || return 0.0im
    tx,tz = (x-xs[i])/step(xs),(z-zs[j])/step(zs)
    lerp(lerp(field[i,j],field[i+1,j],tx),lerp(field[i,j+1],field[i+1,j+1],tx),tz)
end

include("../../OOTTechnicalNoise.jl")
BLAS.set_num_threads(1)

const cfg = OOT.initialize_oot(; geometry=:combined, atom_count=1, total_steps=1,
    time_step=1e-5, auxiliary_power=.020, auxiliary_wavelength=LAMG, auxiliary_waist=IMAGE_WAIST,
    auxiliary_half_angle=.0005, displaced_power=0., detuning=-100e3, gravity=GRAV,
    vertical_cooling_imbalance=.028, beam_intensity=OOT.cooling_saturation_intensity,
    beam_waist=.015, auxiliary_waist_cutoff=false, escape_distance=1.)
const AXES = map(cfg.trap.pairs) do pair
    u,k = collect(pair.grating),collect(pair.propagation)
    (;u,k,v=cross(k,u))
end
const Z = (0.,0.,0.)
const relay = relay_table(;dx=2e-6)
const UNIT = ntuple(i->ntuple(j->Float64(i==j),3),3)
const GRID = range(-900e-6,900e-6;length=19)
const DT = 20e-6
const TIM = range(0.,.1;step=DT)
const AMPLITUDES = [0., .0035π, .022, .044, .088, .176, .055, .066, .077]
const HSTEP = .008
const FC = NA/LAMG
const PIXEL_PASS = sqrt(π)*FC*PIXEL
const RESP = OOT.angled_responses(cfg.trap.pair_responses)
const NOPT = 9

function moments(r,i,p)
    (;u,k,v)=AXES[i]
    x,y,z=dot(u,r),dot(v,r),dot(k,r)
    γ=1+im*z/(π*relay.waist^2/LAMG)
    ey=exp(-(y/relay.waist)^2/γ)/sqrt(γ)
    a=interpolate(relay.a,x,z,relay)*exp(p[3i-1])
    b=interpolate(relay.b,x,z,relay)*exp(p[3i]+im*p[3i-2])
    E=sqrt(sum(cfg.trap.pairs[i].beam.powers))*relay.amplitude*ey.*(a.*u.-b.*v)
    intensity=sum(abs2,E)
    spin=real.((im/2).*cross(conj(E),E))
    Q=real.(conj(E)*transpose(E))-(intensity/3)*I
    (;intensity,spin,Q)
end

function prepared(r,p)
    trap=cfg.trap
    hf(x,t)=OOT.transverse_hamiltonians(trap.pairs,RESP,x,OOT.has_tensor(trap);optical_moments=i->moments(x,i,p))
    h=hf(r,trap)
    h,map(m->eigen(Hermitian(m)),h),OOT.stark_derivatives(r,trap;hamiltonians=hf)
end

function rates(r,v,prep)
    h,levels,d=prep
    A=OOT.local_optical_operators(cfg,levels,v,r)
    G=OOT.lindblad_generator(h,(A,(map(adjoint,A)...,OOT.SPONTANEOUS_OPERATORS...)))
    g,e=OOT.lindblad_stationary(G)
    F=MASS.*collect(GRAV)
    D=zeros(3)
    for (L,l) in zip(A,cfg.molasses_lasers)
        ab=real(tr(L*g*L'))
        ind=real(tr(L'*e*L))
        k=OOT.laser_direction(l)
        p=OOT.HPLANCK*l.frequency/OOT.C0
        F .+= p*(ab-ind).*k
        D .+= p^2*(ab+ind).*(k.^2)
    end
    F.-=PHYS.HBAR.*[real(tr(g*x[1])+tr(e*x[2])) for x in d]
    D .+= OOT.OpticalPumping.GAMMA*real(tr(e))*HKG^2/3
    F,D,g,e
end

function buildgrid()
    n=length(GRID)
    a=Array{Float64}(undef,15+4NOPT,n,n,n)
    Threads.@threads :dynamic for idx in 1:n^3
        i,j,k=Tuple(CartesianIndices((n,n,n))[idx])
        r=(GRID[i],GRID[j],GRID[k])
        p=zeros(NOPT)
        prep=prepared(r,p)
        F,D,g,e=rates(r,Z,prep)
        β=hcat([-(first(rates(r,.004 .*u,prep))-first(rates(r,-.004 .*u,prep)))/.008 for u in UNIT]...)
        a[1:15,i,j,k].=(F...,β...,D...)
        for jopt in 1:NOPT
            p[jopt]=HSTEP
            urged=prepared(r,p)
            shifted=first(rates(r,Z,urged))
            a[15+3jopt-2:15+3jopt,i,j,k].=(shifted-F)/HSTEP
            # Hellmann–Feynman force contribution from the screen's own spatial derivatives.
            dh=map(-,urged[1],prep[1])
            a[15+3NOPT+jopt,i,j,k]=-PHYS.HBAR*real(tr(g*dh[1])+tr(e*dh[2]))/HSTEP
            p[jopt]=0.
        end
    end
    a
end

function query!(b,a,r)
    x=ntuple(i->(r[i]-first(GRID))/step(GRID)+1,3)
    all(v->1<=v<length(GRID),x) || return false
    i,j,k=floor.(Int,x)
    u,v,w=x.-(i,j,k)
    fill!(b,0.)
    @inbounds for iz in 0:1,iy in 0:1,ix in 0:1
        weight=(ix==0 ? 1-u : u)*(iy==0 ? 1-v : v)*(iz==0 ? 1-w : w)
        for l in eachindex(b)
            b[l]+=weight*a[l,i+ix,j+iy,k+iz]
        end
    end
    true
end

# Per arm: uniform differential drive, a 250 µm spatial-wavelength component
# in quadrature, and six modes approximating the pupil-filtered pixel spectrum.
# An independent copy is used for common optical phase. Uniform common phase cancels.
const NPIX = 6
const MODES = 3+NPIX

function make_modes()
    rng=Xoshiro(1412)
    [begin
        θ=2π*rand(rng)
        smooth=(4000cos(θ),4000sin(θ))
        pixel=[begin
            f=FC*sqrt(rand(rng))
            angle=2π*rand(rng)
            (f*cos(angle),f*sin(angle),2π*rand(rng))
        end for j in 1:NPIX]
        [(0.,0.,0.),(smooth...,0.),(smooth...,π/2),pixel...]
    end for i in 1:6]
end
const SCREENS = make_modes()
const WEIGHTS = [.8,.5,.5,(sqrt(.11/NPIX)*PIXEL_PASS for _ in 1:NPIX)...]
const LINES = [(60.,1.),(120.,.7),(180.,.25),(240.,.18),(360.,.08),(1200.,.18),(2400.,.06)]
const TRACE = OOTTechnicalNoise.noise_trace(TIM; channels=6MODES,rms=1.,fmin=20.,fmax=500.,
    psd=f->.18^2*20/f^2,lines=LINES,seed=60363).values

# Linearized coherent pupil propagation for each transmitted Fourier mode.
# The small carrier-sideband shear, Gaussian diffraction over sub-mm
# distances, and phase-to-amplitude terms beyond first order are neglected.
function optics!(p,dp,r,it,amp;common_only=false)
    fill!(p,0.)
    fill!(dp,0.)
    iszero(amp) && return
    for i in 1:3
        (;u,k,v)=AXES[i]
        x,y,z=dot(u,r),dot(v,r),dot(k,r)
        for kind in 1:2
            kind==2 && common_only && continue
            m=2i+kind-2
            for (j,(fx,fy,φ)) in enumerate(SCREENS[m])
                kind==1 && j==1 && continue
                q=2π*(fx*x+fy*y)+φ
                d=π*LAMG*(fx^2+fy^2)
                sq,cq=sincos(q)
                sz,cz=sincos(z*d)
                α=amp*WEIGHTS[j]*TRACE[it,MODES*(m-1)+j]
                phase=α*cq*cz
                logA=α*cq*sz
                p[3i]+=logA
                if kind==1
                    p[3i-1]+=logA
                else
                    p[3i-2]+=phase
                end
                for l in 1:3
                    dq=2π*(fx*u[l]+fy*v[l])
                    da=α*(-sq*dq*sz+cq*d*k[l]*cz)
                    dp[l,3i]+=da
                    if kind==1
                        dp[l,3i-1]+=da
                    else
                        dp[l,3i-2]+=α*(-sq*dq*cz-cq*d*k[l]*sz)
                    end
                end
            end
        end
    end
end

function initial_cloud()
    positions = readdlm(joinpath(@__DIR__,"initial.csv"), ',', Float64)
    [positions[i,:] for i in axes(positions,1)]
end

function acceleration(b,p,dp,v)
    ntuple(i->(b[i]-sum(b[3+i+3*(j-1)]*v[j] for j in 1:3)
        +sum(b[15+3*(j-1)+i]*p[j]+b[15+3NOPT+j]*dp[i,j] for j in 1:NOPT))/MASS,3)
end

function simulate(a,init,amp; common_only=false)
    out=fill(NaN32,6,length(TIM)÷5+1,length(init))
    Threads.@threads :dynamic for j in eachindex(init)
        rng=Xoshiro(31415+7919j)
        r,v=Tuple(init[j][1:3]),Tuple(init[j][4:6])
        b,p,dp=zeros(size(a,1)),zeros(NOPT),zeros(3,NOPT)
        for it in eachindex(TIM)
            (it-1)%5==0 && (out[:,(it-1)÷5+1,j].=(r...,v...))
            it==length(TIM) && break
            query!(b,a,r) || break
            optics!(p,dp,r,it,amp;common_only)
            acc=acceleration(b,p,dp,v)
            v=v.+DT.*acc.+ntuple(i->sqrt(DT*max(b[12+i],0.))/MASS*randn(rng),3)
            r=r.+DT.*v
        end
    end
    out
end

function center(a)
    r=Z
    b=zeros(size(a,1))
    p=zeros(NOPT)
    dp=zeros(3,NOPT)
    f(x)=(query!(b,a,x);collect(acceleration(b,p,dp,Z)))
    jac(x) = hcat([(f(x.+10e-6.*u)-f(x.-10e-6.*u))/20e-6 for u in UNIT]...)
    for j in 1:20
        δ=jac(r)\f(r)
        r=r.-Tuple(δ)
        norm(δ)<1e-9 && break
    end
    K=jac(r)
    f0=f(r)
    β=reshape(copy(b[4:12]),3,3)/MASS
    mechanical=eigvals([zeros(3,3) Matrix{Float64}(I,3,3);K -β])
    @info "Reference equilibrium" r f0 mechanical
    r,K,mechanical
end

function field(r,it,amp,p,dp;common_only=false)
    optics!(p,dp,r,it,amp;common_only)
    g=cfg.trap.excited.gF
    coeff=PHYS.vector_stark_scale(1.5)/(PHYS.MU_B*g)
    coeff.*sum(RESP[i][2].vector.*moments(r,i,p).spin for i in 1:3)
end

function diagnostics(a,r0,amp;common_only=false)
    b,p,dp=zeros(size(a,1)),zeros(NOPT),zeros(3,NOPT)
    f(r,it)=(query!(b,a,r);optics!(p,dp,r,it,amp;common_only);collect(acceleration(b,p,dp,Z)))
    data=Float64[]
    for it in 1:5:length(TIM)
        # Continue the local mechanical root. At elevated noise the local branch
        # may cease to exist; flag those samples instead of reporting Newton's last iterate.
        r=r0
        for trial in 1:8
            F=f(r,it)
            norm(F)<.02 && break
            J=hcat([(f(r.+3e-6.*u,it)-f(r.-3e-6.*u,it))/6e-6 for u in UNIT]...)
            δ=pinv(J)*F
            norm(δ)>75e-6 && (δ .*=75e-6/norm(δ))
            r=r.-Tuple(δ)
        end
        F=f(r,it)
        J=hcat([(f(r.+3e-6.*u,it)-f(r.-3e-6.*u,it))/6e-6 for u in UNIT]...)
        query!(b,a,r)
        β=reshape(copy(b[4:12]),3,3)/MASS
        stable=norm(F)<.02 && maximum(real,eigvals([zeros(3,3) Matrix{Float64}(I,3,3);J -β]))<0
        G=hcat([(field(r0.+2e-6.*u,it,amp,p,dp;common_only)-field(r0.-2e-6.*u,it,amp,p,dp;common_only))/4e-6 for u in UNIT]...)
        append!(data,(TIM[it],(stable ? r : (NaN,NaN,NaN))...,stable,G...))
    end
    permutedims(reshape(data,14,:))
end

function main()
    if isfile(joinpath(@__DIR__,"field_grid.jls"))
        a=deserialize(joinpath(@__DIR__,"field_grid.jls"))
    else
        @info "Building dressed-state force grid" points=length(GRID)^3
        a=buildgrid()
        serialize(joinpath(@__DIR__,"field_grid.jls"),a)
    end
    r0,_,modes=center(a)
    init=initial_cloud()
    writedlm(joinpath(@__DIR__,"noise.csv"),hcat(TIM,TRACE),',')
    writedlm(joinpath(@__DIR__,"mechanical.csv"),hcat(real.(modes),imag.(modes)),',')
    for (name,amp,common_only) in vcat([(string(i),amp,false) for (i,amp) in enumerate(AMPLITUDES)],[("common",.044,true)])
        @info "Running matched ensemble" name amp
        out=simulate(a,init,amp;common_only)
        write(joinpath(@__DIR__,"atoms_"*name*".f32"),out)
        writedlm(joinpath(@__DIR__,"optics_"*name*".csv"),diagnostics(a,r0,amp;common_only),',')
    end
end

abspath(PROGRAM_FILE)==(@__FILE__) && main()
