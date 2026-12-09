include(joinpath(@__DIR__,"..","..","..","SullivanPhaseSpaceBenchmark.jl"))

module SullivanTrajectoryComparison

using CairoMakie, DelimitedFiles, LinearAlgebra, Printf, Statistics
import ..SullivanPhaseSpaceBenchmark as Benchmark

const FIELD = Benchmark.Field
const W = Benchmark.W
const DURATION = Benchmark.DURATION
const ARCHIVE_STEPS = Benchmark.SAMPLES-1
const RK_STEPS = 16ARCHIVE_STEPS

function axial_field(models)
    # Each quad has the same on-axis geometry. Reuse its Gaussian mode
    # parameters and signed field amplitude for the fourfold sum.
    modes = ntuple(4) do i
        mode = models.opt.modes[i]
        (;z0=mode.center[3],r0sq=sum(abs2,mode.center),kz=mode.k[3],
          w2=mode.beam.waists[1]^2,rayleigh=π*mode.beam.waists[1]^2/mode.beam.wavelength,
          peak=-4FIELD.mode_field(mode,mode.center)[3])
    end
    function bz(z)
        sum(modes) do m
            radius2 = (1-m.kz^2)*z^2-2m.z0*z+m.r0sq
            width_factor = 1+(z*m.kz/m.rayleigh)^2
            return m.peak/width_factor * exp(-2radius2/(m.w2*width_factor))
        end
    end
    # Verify the algebraic reduction against the validated 3D field.
    xs = range(-.1,.1;length=1001)
    error = maximum(abs(bz(z)-models.oot(z)) for z in xs)
    @assert error < 1e-15
    return bz,error
end

function archived_step(a,z,v,h)
    r1 = z+h*v
    v1 = v+h*a(r1,v)
    return r1+h*v1,v1
end

function rk4_step(a,z,v,h)
    a1 = a(z,v)
    v2 = v+h*a1/2
    a2 = a(z+h*v/2,v2)
    v3 = v+h*a2/2
    a3 = a(z+h*v2/2,v3)
    v4 = v+h*a3
    a4 = a(z+h*v3,v4)
    return z+h*(v+2v2+2v3+v4)/6,v+h*(a1+2a2+2a3+a4)/6
end

function endpoint(step,a,z,v,n)
    h = DURATION/n
    for _ in 1:n
        z,v = step(a,z,v,h)
    end
    return z,v
end

captured(z) = abs(z)<W/2

function capture_intervals(step,a,z,n; dv=.025,vmin=0.,vmax=36.)
    velocities = collect(vmin:dv:vmax)
    flags = [captured(first(endpoint(step,a,z,v,n))) for v in velocities]
    @assert !last(flags)
    edges = Float64[]
    for i in 1:length(flags)-1
        flags[i]==flags[i+1] && continue
        lo,hi = velocities[i],velocities[i+1]
        while hi-lo>1e-7
            mid = (lo+hi)/2
            if captured(first(endpoint(step,a,z,mid,n)))==flags[i]
                lo = mid
            else
                hi = mid
            end
        end
        push!(edges,(lo+hi)/2)
    end
    first(flags) && pushfirst!(edges,vmin)
    return [(edges[i],edges[i+1]) for i in 1:2:length(edges)-1]
end

function reproduction(d,cs;physical=false)
    archive = readdlm(joinpath(d,"archive_trajectories.csv"),',',Float64;skipstart=1)
    @assert size(archive,1)==2*11*Benchmark.SAMPLES
    fig = Figure(size=(865,760))
    maps = readdlm(joinpath(d,"..","acceleration","comparison_map.csv"),',',Float64;skipstart=1)
    x,v = unique(maps[:,1]),unique(maps[:,2])
    errors = zeros(2,2)
    outputs = zeros(size(archive,1),6)
    h = DURATION/ARCHIVE_STEPS
    heat = nothing
    for (j,case) in enumerate(cs)
        ax = Axis(fig[j,1];title=case.name,xlabel=j==2 ? "Normalized position z/w" : "",
            ylabel="Axial velocity (m/s)")
        panel = permutedims(reshape(maps[:,4+j],length(v),length(x)))
        heat = heatmap!(ax,x,v,panel./1e3;colormap=cgrad([:blue,:white,:red]),colorrange=(-4,4))
        for initial_v in Benchmark.LAUNCH_SPEEDS
            ids = findall(i->archive[i,1]==j-1 && archive[i,2]==initial_v,axes(archive,1))
            rows = archive[ids,:]
            @assert size(rows,1)==Benchmark.SAMPLES
            z,vz = rows[1,4],rows[1,5]
            for (i,row) in enumerate(ids)
                outputs[row,:] .= (j-1,initial_v,rows[i,3],z,vz,rows[i,6])
                if i<length(ids)
                    if physical
                        for _ in 1:16
                            z,vz = rk4_step(case.a,z,vz,h/16)
                        end
                    else
                        z,vz = archived_step(case.a,z,vz,h)
                    end
                end
            end
            physical || @assert captured(outputs[ids[end],4])==Bool(rows[end,6])
            err = maximum(abs.(outputs[ids,4:5].-rows[:,4:5]);dims=1)
            errors[j,:] = max.(errors[j,:],vec(err))
            style = Bool(rows[end,6]) ? :solid : :dash
            lines!(ax,rows[:,4]./W,rows[:,5];color=:black,linewidth=2,linestyle=style)
            marks = 1:20:length(ids)
            if physical
                physical_style = captured(outputs[ids[end],4]) ? :solid : :dash
                lines!(ax,outputs[ids,4]./W,outputs[ids,5];color=:gold,linewidth=1.7,linestyle=physical_style)
            else
                scatter!(ax,outputs[ids[marks],4]./W,outputs[ids[marks],5];color=:gold,markersize=4)
            end
        end
        limits!(ax,-2,2,-24,24)
    end
    Colorbar(fig[1:2,2],heat;label="Axial acceleration (10³ m/s²)")
    Legend(fig[3,1:2],[LineElement(color=:black),LineElement(color=:black,linestyle=:dash),
                      physical ? LineElement(color=:gold) : MarkerElement(color=:gold,marker=:circle,markersize=7)],
           ["Archive captured","Archive uncaptured",physical ? "Physical RK4" : "Julia samples"];orientation=:horizontal,
           framevisible=false,tellwidth=false)
    open(joinpath(d,physical ? "physical_trajectory_comparison.csv" : "trajectory_comparison.csv"),"w") do io
        println(io,"mode_0_oot_1_mot,v0_m_s,t_s,archive_z_m,archive_v_m_s,archive_captured,julia_z_m,julia_v_m_s")
        writedlm(io,hcat(archive,outputs[:,4:5]),',')
    end
    save(joinpath(d,physical ? "physical_trajectory_overlay.png" : "trajectory_overlay.png"),fig;px_per_unit=2)
    return errors
end

function capture_plot(d,cs)
    x = range(-2.,2.;length=101)
    v = range(-24.,24.;length=121)
    fig = Figure(size=(1050,775))
    methods = (("Archived update",archived_step,ARCHIVE_STEPS),
               ("Physical ODE · RK4",rk4_step,4ARCHIVE_STEPS))
    open(joinpath(d,"capture_boundary.csv"),"w") do io
        println(io,"integrator,mode,z0_over_w,v0_m_s,captured")
        for (i,(method,step,n)) in enumerate(methods), (j,case) in enumerate(cs)
            mask = Matrix{Float64}(undef,length(x),length(v))
            Threads.@threads for k in eachindex(x)
                for l in eachindex(v)
                    z,_ = endpoint(step,case.a,x[k]*W,v[l],n)
                    mask[k,l] = captured(z)
                end
            end
            ax = Axis(fig[i,j];title="$(case.name) · $method",
                xlabel=i==2 ? "Initial position z₀/w" : "",
                ylabel=j==1 ? "Initial axial velocity (m/s)" : "")
            cmap = cgrad([:gray90,:dodgerblue3],categorical=true)
            heatmap!(ax,x,v,mask;colormap=cmap,colorrange=(0,1))
            limits!(ax,-2,2,-24,24)
            for k in eachindex(x), l in eachindex(v)
                @printf(io,"%s,%s,%.6f,%.6f,%d\n",i==1 ? "archive" : "rk4",case.name,x[k],v[l],Int(mask[k,l]))
            end
        end
    end
    Legend(fig[3,1:2],[PolyElement(color=:dodgerblue3),PolyElement(color=:gray90)],
           ["Captured at 50 ms","Uncaptured at 50 ms"];orientation=:horizontal,
           framevisible=false,tellwidth=false)
    save(joinpath(d,"capture_boundary.png"),fig;px_per_unit=2)
end

function main(d=@__DIR__;physical_only=false)
    optics = Benchmark.archive_optics()
    bz,axial_error = axial_field(optics)
    cases = ((name="OOT",a=(z,v)->Benchmark.acceleration(z,v,bz),reported=12.0),
             (name="MOT",a=(z,v)->Benchmark.acceleration(z,v,optics.mot),reported=10.1))
    if physical_only
        reproduction(d,cases;physical=true)
        return
    end
    errors = reproduction(d,cases)
    reproduction(d,cases;physical=true)
    open(joinpath(d,"validation.txt"),"w") do io
        @printf(io,"Archive: z₀/w=−2, v₀=0:2:20 m/s, 400 samples over 50 ms, h=%.9g µs, capture |z(50 ms)/w|<0.5\n",1e6DURATION/ARCHIVE_STEPS)
        @printf(io,"Maximum axial-field reduction error %.3g T within ±0.1 m\n",axial_error)
        for (i,case) in enumerate(cases)
            @printf(io,"%s: maximum trajectory errors %.9g m, %.9g m/s\n",case.name,errors[i,1],errors[i,2])
            @assert errors[i,1]<1e-6 && errors[i,2]<1e-3
            for (label,step) in (("Archived",archived_step),("Physical RK4",rk4_step))
                speeds = Float64[]
                for multiplier in (1,2,4,8,16)
                    n = multiplier*ARCHIVE_STEPS
                    intervals = capture_intervals(step,case.a,-2W,n)
                    @assert !isempty(intervals)
                    threshold = last(last(intervals))
                    push!(speeds,threshold)
                    @printf(io,"  %s, h=%.8f µs: capture %.8f m/s, Δ vs paper %+.8f, intervals %s\n",
                            label,1e6DURATION/n,threshold,threshold-case.reported,string(intervals))
                end
                fine = capture_intervals(step,case.a,-2W,16*ARCHIVE_STEPS;dv=.01)
                fine_edge = last(last(fine))
                lo = min(fine_edge,speeds[end]) - .05
                hi = max(fine_edge,speeds[end]) + .05
                local_scan = capture_intervals(step,case.a,-2W,16*ARCHIVE_STEPS;
                                               dv=.0001,vmin=lo,vmax=hi)
                @printf(io,"  %s finest-step 0.01 scan and local 0.0001 scan: %s, %s\n",
                        label,string(fine),string(local_scan))
                @printf(io,"  %s finest-step change %.9g m/s\n",label,abs(speeds[end]-speeds[end-1]))
            end
        end
    end
    print(read(joinpath(d,"validation.txt"),String))
    capture_plot(d,cases)
end

end

if abspath(PROGRAM_FILE)==(@__FILE__)
    SullivanTrajectoryComparison.main(filter(!=("--physical"),ARGS)...;physical_only="--physical" in ARGS)
end
