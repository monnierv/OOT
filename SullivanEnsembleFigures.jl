include("SullivanEnsembleBenchmark.jl")

module SullivanEnsembleFigures

using Statistics, LinearAlgebra, Printf, Serialization, CairoMakie
import ..SullivanEnsembleBenchmark as Benchmark

const TO_MK = 1e3*Benchmark.MASS/Benchmark.KB
const REGION_RADIUS = 1e-3
const REGION_SPEED = .5

function in_region(result)
    radii = dropdims(sum(abs2,result.R;dims=1);dims=1)
    speeds = dropdims(sum(abs2,result.V;dims=1);dims=1)
    return (radii .< REGION_RADIUS^2) .& (speeds .< REGION_SPEED^2)
end

function wilson(k,n)
    estimate = k/n
    z = 1.96
    center = (estimate+z^2/(2n))/(1+z^2/n)
    halfwidth = z*sqrt(estimate*(1-estimate)/n+z^2/(4n^2))/(1+z^2/n)
    return center-halfwidth,center+halfwidth
end

function curves(result)
    mask = in_region(result)
    n = size(mask,2)
    captured = vec(sum(mask;dims=2))
    temp = vec(mean(abs2,result.V[3,:,:];dims=2)).*TO_MK
    rms = sqrt.(vec(mean(abs2,result.R[3,:,:];dims=2))).*1e6
    captured_temp = fill(NaN,length(result.t))
    captured_rms = copy(captured_temp)
    for i in eachindex(result.t)
        selection = view(mask,i,:)
        if captured[i]>=2
            captured_temp[i] = TO_MK*mean(abs2,result.V[3,i,selection])
            captured_rms[i] = 1e6sqrt(mean(abs2,result.R[3,i,selection]))
        end
    end
    intervals = [wilson(k,n) for k in captured]
    return (;temp,rms,captured_temp,captured_rms,fraction=captured./n,intervals)
end

function moments(result,indices,atoms)
    length(atoms)>1 || return (temperature=(NaN,NaN),axial=(NaN,NaN),radial=(NaN,NaN))
    T = TO_MK .* vec(mean(abs2,result.V[3,indices,atoms];dims=1))
    z = 1e6 .* sqrt.(vec(mean(abs2,result.R[3,indices,atoms];dims=1)))
    radial = [1e6sqrt(mean(sum(abs2,result.R[:,i,j]) for i in indices)) for j in atoms]
    assess(a) = (mean(a),std(a;corrected=false)/sqrt(length(a)))
    return (temperature=assess(T),axial=assess(z),radial=assess(radial))
end

function summarize(io,checkpoint,label)
    r = checkpoint.result
    n = size(r.R,3)
    end_mask = in_region(r)[end,:]
    println(io,label)
    println(io,"Initial σr and σv: ",checkpoint.σr," m, ",checkpoint.σv," m/s")
    println(io,"Gradient G/cm: ",checkpoint.gradient .* 100)
    println(io,"Full-run all atoms (mean, SEM): ",moments(r,eachindex(r.t),1:n))
    window = findall(>=(.008),r.t)
    early = findall(t->.006<=t<.008,r.t)
    println(io,"Final 1.98 ms, final in-region atoms (mean, SEM): ",moments(r,window,findall(end_mask)))
    println(io,"6–8 ms, same cohort (mean, SEM): ",moments(r,early,findall(end_mask)))
    @printf(io,"Final capture: %d/%d. Wilson interval: %.4f–%.4f\n",
            count(end_mask),n,wilson(count(end_mask),n)...)
    println(io,"Mean 399 nm spontaneous events/atom: ",mean(r.scat))
    println(io,"Mean 1077 nm events/atom: ",mean(r.aux))
    println(io)
end

function plot_curves(checkpoints,output;archive_setup=false)
    t = 1e3.*first(checkpoints).result.t
    fig = Figure(size=(880,820))
    scale = archive_setup ? identity : log10
    T = Axis(fig[1,1],ylabel="Axial temperature (mK)",yscale=scale)
    z = Axis(fig[2,1],ylabel="Axial RMS cloud radius (µm)",yscale=scale)
    capture = Axis(fig[3,1],xlabel="Time (ms)",ylabel="Fraction in capture region")
    for (i,x) in enumerate(checkpoints)
        r = x.result
        a = curves(r)
        color = Makie.wong_colors()[i]
        l = (r.mode===:OOT ? "OOT" : "MOT")
        if !archive_setup
            lines!(T,t,a.temp;color,linestyle=:dash,alpha=.6)
            lines!(z,t,a.rms;color,linestyle=:dash,alpha=.6)
        end
        lines!(T,t,archive_setup ? a.temp : a.captured_temp;color,linewidth=2)
        lines!(z,t,archive_setup ? a.rms : a.captured_rms;color,linewidth=2)
        band!(capture,t,first.(a.intervals),last.(a.intervals);color=(color,.13))
        lines!(capture,t,a.fraction;color,label=l,linewidth=2)
    end
    ylims!(capture,0,1.02)
    linkxaxes!(T,z,capture)
    hidexdecorations!(T;grid=false,ticks=false)
    hidexdecorations!(z;grid=false,ticks=false)
    Legend(fig[0,1],capture;orientation=:horizontal,tellwidth=false,framevisible=false)
    if !archive_setup
        Legend(fig[4,1],[LineElement(color=:black),LineElement(color=:black,linestyle=:dash)],
                ["Atoms in capture region","All atoms"];orientation=:horizontal,
                framevisible=false,tellwidth=false)
    end
    save(output,fig;px_per_unit=2)
end

function main(d=joinpath(@__DIR__,"figures","sullivan_fig4");archive_setup=false)
    suffix = archive_setup ? "_archive" : ""
    datasets = [deserialize(joinpath(d,string(mode,suffix,"_trajectory.jls")))
                for mode in (:OOT,:MOT)]
    table = joinpath(d,archive_setup ? "archive_control_comparison.txt" : "comparison.txt")
    open(table,"w") do io
        for checkpoint in datasets
            summarize(io,checkpoint,string(checkpoint.result.mode,archive_setup ? " cold control" : " paper-parameter run"))
        end
    end
    plot_curves(datasets,joinpath(d,archive_setup ? "archive_matched_control.png" :
                                                           "temperature_radius_capture.png");archive_setup)
    print(read(table,String))
end

end

if abspath(PROGRAM_FILE)==(@__FILE__)
    SullivanEnsembleFigures.main(filter(!=("archive"),ARGS)...;archive_setup="archive" in ARGS)
end
