isdefined(@__MODULE__,:OOTVisualizer) || include(joinpath(@__DIR__,"..","..","OOTVisualizer.jl"))
using Printf, LinearAlgebra

function progress_bar(label)
    lock_progress = ReentrantLock()
    last_percent = Ref(-2)
    return (done,total)->lock(lock_progress) do
        percent = clamp(fld(100done,total),0,100)
        done==0 && (last_percent[]=-2)
        (percent<=last_percent[] || (percent<100 && percent<last_percent[]+2)) && return
        last_percent[]=percent
        filled = fld(percent,4)
        @printf("\r%-24s [%s%s] %3d%%",label,repeat("=",filled),repeat(" ",25-filled),percent)
        percent==100 && println()
        flush(stdout)
    end
end

function load_maps(label;kwargs...)
    println("Loading or computing "*label*"…")
    progress=progress_bar(label)
    return OOTVisualizer.precompute(;kwargs...,progress=(n,total)->begin
        "--cache-only" in ARGS && error("No matching force cache. Run without --cache-only to compute it.")
        progress(n,total)
    end)
end

function write_forces(t,filename)
    n=length(t.coords)
    ns=length(t.detunings)
    forces=Array{Float32}(undef,2,n,n,ns)
    for k in 1:ns,j in 1:n,i in 1:n
        forces[1,i,j,k],forces[2,i,j,k]=1e24 .* t.field[i,j,k]
    end
    mktemp(@__DIR__) do tmp,io
        write(io,htol.(reinterpret(UInt32,vec(forces))))
        close(io)
        mv(tmp,joinpath(@__DIR__,filename);force=true)
    end
    @printf("%s: %d × %d grid, %d detunings, %d checks, max interpolation error %.4g%% of peak\n",
            filename,n,n,ns,length(t.checks),100maximum(q->q.error_over_peak,t.checks))
end

wide=load_maps("Wide force maps")
fine=load_maps("Central force maps";extent_um=125.)
wide200=load_maps("Wide 200 µm maps";angled_waist=200e-6)
fine200=load_maps("Central 200 µm maps";extent_um=125.,angled_waist=200e-6)
@assert wide.detunings==wide200.detunings && fine.detunings==fine200.detunings
displaced100,angled100=OOTVisualizer.center_scalar_shifts(100e-6)
displaced120,angled120=OOTVisualizer.center_scalar_shifts(120e-6)
# Keep the same effective endpoint detunings, rounded to the slider's 5 Hz step.
bounds120=(5round((OOTVisualizer.START_HZ+displaced120-displaced100+angled120-angled100)/5),
           5round((OOTVisualizer.END_HZ+displaced120-displaced100)/5))
println("120 µm bare detuning bounds (Hz): ",bounds120)
step120=nextfloat((last(bounds120)-first(bounds120))/(length(wide.detunings)-1))
wide120=load_maps("Wide 120 µm maps";angled_waist=120e-6,bounds=bounds120,step_hz=step120)
fine120=load_maps("Central 120 µm maps";extent_um=125.,angled_waist=120e-6,bounds=bounds120,step_hz=step120)
write_forces(wide,"forces.f32")
write_forces(fine,"forces_center.f32")
write_forces(wide120,"forces_120um.f32")
write_forces(fine120,"forces_center_120um.f32")
write_forces(wide200,"forces_200um.f32")
write_forces(fine200,"forces_center_200um.f32")
peak=1e24*maximum(t->maximum(f->hypot(f...),t.field),(wide,fine,wide200,fine200,wide120,fine120))
center_shifts(waist)=join(OOTVisualizer.center_scalar_shifts(waist)./1000,",")

path=joinpath(@__DIR__,"detuning_scan.html")
write(path,replace(read(joinpath(@__DIR__,"viewer.html"),String),
    "__N__"=>string(length(wide.coords)),"__EXTENT__"=>string(last(wide.coords)),
    "__NS__"=>string(length(wide.detunings)),"__FINE_NS__"=>string(length(fine.detunings)),
    "__FINE_EXTENT__"=>string(last(fine.coords)),"__DEFAULT__"=>string(OOTVisualizer.DEFAULT_HZ/1000),
    "__PEAK__"=>string(peak),"__SHIFT_100__"=>center_shifts(100e-6),"__SHIFT_200__"=>center_shifts(200e-6),
    "__SHIFT_120__"=>center_shifts(120e-6),"__START_120__"=>string(first(bounds120)/1000),
    "__END_120__"=>string(last(bounds120)/1000),"__NS_120__"=>string(length(wide120.detunings)),
    "__FINE_NS_120__"=>string(length(fine120.detunings)),"__START__"=>string(first(wide.detunings)/1000),
    "__END__"=>string(last(wide.detunings)/1000)))
println(path)
