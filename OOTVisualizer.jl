"""Interactive detuning scan for the combined angled and displaced OOT."""
module OOTVisualizer

include("OOTDisplacedVisualizer.jl")
import .OOTDisplacedVisualizer as V
using LinearAlgebra, Printf, SHA, Serialization

export visualize_detuning_scan

const O = V.OOT
const P = V.P
const MK = V.MK
const START_HZ = -1_050_000.
const END_HZ = -500_000.
const DEFAULT_HZ = END_HZ
const DEFAULT_STEP_HZ = 2371.
const EXTENT_UM = 500.
const ANGLED_REFERENCE_POWER_W = 51.5e-3
const ANGLED_MAX_FRACTION = (-531_285. - START_HZ)/(-531_285. - (-2_846_915.))
const ANGLED_POWER_W = ANGLED_REFERENCE_POWER_W*ANGLED_MAX_FRACTION

function angled_fraction(detuning_hz,bounds=(START_HZ,END_HZ))
    lo,hi=bounds
    return clamp((hi-detuning_hz)/(hi-lo),0.,1.)
end

function center_scalar_shifts(waist)
    data=position_data(configuration(;angled_waist=waist),(0.,0.,0.))
    shift(H)=real(tr(H[2])/4-tr(H[1])/2)/(2π)
    return shift(data.H_displaced),shift(data.H_angled)
end
const Γ = O.OpticalPumping.GAMMA
const U = P.to_cooling_frame((1.,0.,0.))
const W = P.to_cooling_frame((0.,1.,1.))./sqrt(2)
const TRACE = [1,4,5,10,15,20]

function configuration(;angled_waist=100e-6)
    angled = V.model(;power=ANGLED_POWER_W,waist=angled_waist)
    displaced = merge(V.model(;power=.206,waist=500e-6,separation=200e-6),
                      (;helicities=(-1,-1,-1)))
    V.combined_beat_spacing(displaced,angled)
    cooling = O.initialize_oot(;geometry=:transverse,detuning=START_HZ)
    @assert ntuple(i->cooling.molasses_lasers[2i-1].polarization,3)==
        (O.RIGHT_CIRCULAR,O.LEFT_CIRCULAR,O.LEFT_CIRCULAR)
    return (;angled,displaced,cooling)
end

function position_data(config,r)
    (;angled,displaced,cooling) = config
    H_displaced = V.displaced_hamiltonians(displaced,r)
    H_angled = O.transverse_hamiltonians(angled.pairs,angled.alpha,r,true)
    dipoles = map(cooling.molasses_lasers,cooling.pumping.dipoles) do beam,D
        scale = sqrt((Γ/2)*beam.intensity*O.beam_envelope(beam,r)/O.cooling_saturation_intensity)
        scale .* D
    end
    directions = map(cooling.molasses_lasers) do beam
        a = O.laser_direction(beam)
        (dot(a,U),dot(a,W))
    end
    return (;H_displaced,H_angled,dipoles,directions)
end

function prepared(data,fraction)
    H = map((d,a)->d+fraction*a,data.H_displaced,data.H_angled)
    g,e = map(h->eigen(Hermitian(h)),H)
    strengths = map(D->e.vectors' * D * g.vectors,data.dipoles)
    spontaneous = map(D->g.vectors'*D*e.vectors,O.SPONTANEOUS_OPERATORS)
    angular = (Diagonal(complex.(g.values .- g.values[1])),Diagonal(complex.(e.values .- e.values[1])))
    base = O.lindblad_generator(angular,((zeros(ComplexF64,4,2),),spontaneous))
    gaps = (2/Γ).*(e.values .- g.values')
    return (;base,gaps,strengths,directions=data.directions)
end

# Same Lindblad generator as the dressed-state solver, in the fixed
# eigenbasis. The spontaneous operators and Hamiltonian are in base.
function add_jumps!(G,A)
    for j in 1:2, i in 1:2, l in 1:4, k in 1:4
        element = A[k,i]*conj(A[l,j])
        gindex = i+2*(j-1)
        eindex = 4+k+4*(l-1)
        G[eindex,gindex] += element
        G[gindex,eindex] += conj(element)
    end
    g=A'*A
    e=A*A'
    # -{L†L,ρ}/2 for absorption and stimulated emission.
    for (loss,n,start) in ((g,2,0),(e,4,4))
        for j in 1:n, i in 1:n, k in 1:n
            col = start+i+n*(j-1)
            G[start+k+n*(j-1),col] -= loss[k,i]/2
            G[start+i+n*(k-1),col] -= loss[j,k]/2
        end
    end
    return g,e
end

function projected_force(p,detuning_hz)
    δ = (4π/Γ)*detuning_hz
    profile = inv.(hypot.(1.,δ .- p.gaps))
    generator = copy(p.base)
    rates = map(p.strengths) do dipole
        add_jumps!(generator,dipole.*profile)
    end
    generator[end,:] .= 0
    generator[end,TRACE] .= Γ
    rhs=zeros(ComplexF64,20)
    rhs[end]=Γ
    stationary = generator\rhs
    ground = reshape(view(stationary,1:4),2,2)
    excited = reshape(view(stationary,5:20),4,4)
    recoil = V.H*(O.resonance+detuning_hz)/P.C0
    return mapreduce((a,b)->a.+b, zip(rates,p.directions)) do (rate,direction)
        g,e = rate
        (recoil*real(tr(g*ground)-tr(e*excited))).*direction
    end
end

position(u,v) = 1e-6.*(u.*U .+ v.*W)

function bracket(values,point)
    i = clamp(searchsortedlast(values,point),1,length(values)-1)
    return i,(point-values[i])/(values[i+1]-values[i])
end

function validate_scan(config,coords,detunings,force)
    bounds=extrema(detunings)
    peak = maximum(hypot(f...) for f in force)
    samples = ((0.,0.,.18),(15.,10.,.28),(-25.,20.,.47),(20.,-30.,.59),
               (-65.,45.,.71),(125.,-75.,.84),(35.,-15.,.93))
    indices = [(argmin(abs.(coords.-u)),argmin(abs.(coords.-v)),
                clamp(round(Int,q*(length(detunings)-1)),1,length(detunings)-1)) for (u,v,q) in samples]
    # Also check the most curved detuning window in each of seven bands.
    for window in Iterators.partition(2:length(detunings)-1,cld(length(detunings)-2,7))
        best = (1,1,first(window))
        curvature = -Inf
        for k in window,j in eachindex(coords),i in eachindex(coords)
            a,b,c = force[i,j,k-1],force[i,j,k],force[i,j,k+1]
            score = hypot((a.-2 .* b .+c)...)
            if score>curvature
                best,curvature = (i,j,k),score
            end
        end
        push!(indices,best)
    end
    checks = map(indices) do (i,j,k)
        det=(detunings[k]+detunings[k+1])/2
        r=position(coords[i],coords[j])
        fraction=angled_fraction(det,bounds)
        angled=V.model(;power=ANGLED_POWER_W*fraction,waist=config.angled.waist)
        f=V.stationary_force(config.displaced,cooling_at(config.cooling,det),r;angled)
        direct=(dot(f,U),dot(f,W))
        exact=projected_force(prepared(position_data(config,r),fraction),det)
        interpolated=0.5 .*(force[i,j,k].+force[i,j,k+1])
        kernel_error=hypot((direct.-exact)...)
        error=hypot((direct.-interpolated)...)
        @assert kernel_error <= 1e-6*peak
        return (;u_um=coords[i],v_um=coords[j],detuning_hz=det,error_N=error,
                error_over_peak=error/peak,kernel_error_N=kernel_error)
    end
    return checks
end

function cooling_at(config,detuning_hz)
    beams = map(config.molasses_lasers) do b
        O.LaserParams(O.resonance+detuning_hz,b.intensity,b.direction,b.polarization;
                      b.axis,b.waist,b.propagation_axis,b.center,b.jones)
    end
    return O.with_lasers(config,beams)
end

function cache_key(nodes,step_hz,extent_um=EXTENT_UM,angled_waist=100e-6,bounds=(START_HZ,END_HZ))
    sources = ("OOTVisualizer.jl","OOTDisplacedVisualizer.jl","OOT.jl","OOTLocalPumping.jl",
               "OOTPhysics.jl","OOTTransverse.jl","PolarizabilityExplorer.jl","Atom.jl","OpticalPumping.jl")
    source_hashes = map(name->bytes2hex(open(sha256,joinpath(@__DIR__,name))),sources)
    return bytes2hex(sha256(join((VERSION,nodes,step_hz,extent_um,angled_waist,bounds,source_hashes...),":")))[1:20]
end

function precompute(;nodes=81,step_hz=DEFAULT_STEP_HZ,extent_um=EXTENT_UM,angled_waist=100e-6,bounds=(START_HZ,END_HZ),cache_dir=joinpath(@__DIR__,"results","detuning_scan"),
                    progress=(n,total)->nothing)
    nodes>=3 && isodd(nodes) && step_hz>0 && isfinite(extent_um) && extent_um>0 || throw(ArgumentError("use odd nodes ≥ 3 and positive detuning step and extent"))
    mkpath(cache_dir)
    path=joinpath(cache_dir,"force_"*cache_key(nodes,step_hz,extent_um,angled_waist,bounds)*".jls")
    isfile(path) && return deserialize(path)
    config=configuration(;angled_waist)
    coords=collect(range(-extent_um,extent_um;length=nodes))
    lo,hi=bounds
    isfinite(lo) && isfinite(hi) && lo<hi || throw(ArgumentError("invalid detuning bounds"))
    detunings=collect(range(lo,hi;length=ceil(Int,(hi-lo)/step_hz)+1))
    field=Array{NTuple{2,Float64}}(undef,nodes,nodes,length(detunings))
    done=Threads.Atomic{Int}(0)
    old_threads=BLAS.get_num_threads()
    BLAS.set_num_threads(1)
    try
        while true
            total=nodes^2
            progress(0,total)
            Threads.@threads for j in eachindex(coords)
                for i in eachindex(coords)
                    data=position_data(config,position(coords[i],coords[j]))
                    for k in eachindex(detunings)
                        det=detunings[k]
                        field[i,j,k]=projected_force(prepared(data,angled_fraction(det,bounds)),det)
                    end
                end
                progress(Threads.atomic_add!(done,nodes)+nodes,total)
            end
            checks=validate_scan(config,coords,detunings,field)
            if maximum(q->q.error_over_peak,checks)<=.01
                tape=(;coords,detunings,field,checks)
                temp,io=mktemp(cache_dir)
                try
                    serialize(io,tape)
                    close(io)
                    mv(temp,path;force=true)
                finally
                    isopen(io) && close(io)
                    isfile(temp) && rm(temp)
                end
                return tape
            end
            length(detunings)>=933 && error("detuning interpolation error exceeds 1% of the peak force")
            detunings=collect(range(lo,hi;length=2length(detunings)-1))
            field=Array{NTuple{2,Float64}}(undef,nodes,nodes,length(detunings))
            done[]=0
        end
    finally
        BLAS.set_num_threads(old_threads)
    end
end

function make_slider!(fig,axis,tape)
    (;coords,detunings,field)=tape
    peak=1e24*maximum(hypot(f...) for f in field)
    floor_color=peak*1e-4
    function force_at(det)
        i,w=bracket(detunings,det)
        return map((a,b)->(1-w).*a.+w.*b,view(field,:,:,i),view(field,:,:,i+1))
    end
    slider=MK.Slider(fig[2,1];range=range(START_HZ,END_HZ;step=5.),startvalue=DEFAULT_HZ)
    force=MK.Observable(force_at(slider.value[]))
    mag=MK.lift(f->map(x->max(floor_color,1e24hypot(x...)),f),force)
    heat=MK.heatmap!(axis,coords,coords,mag;colormap=:viridis,colorscale=log10,
                     colorrange=(floor_color,peak))
    MK.Colorbar(fig[1,2],heat;label="Projected force magnitude (10⁻²⁴ N)")
    ids=range(3,length(coords)-2;length=17)
    idx=round.(Int,collect(ids))
    origins=[MK.Point2f(coords[i],coords[j]) for i in idx for j in idx]
    directions=MK.lift(force) do f
        [begin
            vector=f[i,j]
            length=hypot(vector...)
            MK.Vec2f((length>floor_color/1e24 ? (12/length).*vector : (0.,0.))...)
        end for i in idx for j in idx]
    end
    MK.arrows2d!(axis,origins,directions;color=(:white,.85),minshaftlength=0)
    text=MK.lift(x->@sprintf("%.3f kHz · Angled power %.1f%%",x/1e3,100ANGLED_MAX_FRACTION*angled_fraction(x)),slider.value)
    MK.Label(fig[2,2],text;fontsize=16)
    MK.on(slider.value) do det
        force[]=force_at(det)
    end
    return slider
end

"""Open the single-panel combined OOT scattering-force detuning viewer."""
function visualize_detuning_scan(;nodes=81,step_hz=DEFAULT_STEP_HZ,cache_dir=joinpath(@__DIR__,"results","detuning_scan"))
    @eval import GLMakie
    return Base.invokelatest(open_viewer;nodes,step_hz,cache_dir)
end

function open_viewer(;nodes,step_hz,cache_dir)
    GLMakie.activate!()
    fig=MK.Figure(size=(960,850),fontsize=16)
    ax=MK.Axis(fig[1,1];title="Combined OOT scattering force",
        xlabel="u = x₍g₎ (µm)",ylabel="v = (y₍g₎ + z₍g₎)/√2 (µm)",aspect=MK.DataAspect())
    MK.limits!(ax,-EXTENT_UM,EXTENT_UM,-EXTENT_UM,EXTENT_UM)
    status=MK.Label(fig[2,1:2],"Preparing detuning scan…")
    screen=display(GLMakie.Screen(;title="OOT detuning scan"),fig)
    count=Threads.Atomic{Int}(0)
    total=Threads.Atomic{Int}(nodes^2)
    work=Threads.@spawn precompute(;nodes,step_hz,cache_dir,progress=(n,t)->begin
        total[]=t
        if n==0
            count[]=0
        else
            Threads.atomic_max!(count,n)
        end
    end)
    @async begin
        while !istaskdone(work) && isopen(screen)
            status.text[]="Precomputing force maps · $(count[])/$(total[]) positions"
            sleep(.1)
        end
        if isopen(screen)
            try
                tape=fetch(work)
                delete!(status)
                make_slider!(fig,ax,tape)
            catch error
                status.text[]=sprint(showerror,error)
                @warn "Precomputation failed" exception=(error,catch_backtrace())
            end
        end
    end
    return screen
end

end

if abspath(PROGRAM_FILE)==(@__FILE__)
    if !isempty(ARGS) && first(ARGS)=="--precompute"
        nodes=length(ARGS)>1 ? parse(Int,ARGS[2]) : 81
        report=OOTVisualizer.precompute(;nodes,progress=(n,t)->begin
            if n==0 || n==t || n%(10nodes)==0
                println("Precomputation · ",n,"/",t," positions")
                flush(stdout)
            end
        end)
        for check in report.checks
            println(check)
        end
    else
        screen=OOTVisualizer.visualize_detuning_scan()
        isinteractive() || wait(screen)
    end
end
