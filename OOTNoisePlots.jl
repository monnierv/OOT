include("OOTNoiseStudy.jl")
using CairoMakie

function sampled_cloud(result)
    (;r,centers,axes) = result
    c = r.config
    grid = unique([collect(0:c.record_interval:c.total_steps);c.total_steps])
    t = grid .* c.time_step
    n = c.atom_count
    survival = zeros(length(t))
    widths = fill(NaN,length(t),3)
    temp = copy(widths)
    for j in eachindex(t)
        center = centers[grid[j]+1]
        retained_positions = Vector{Float64}[]
        retained_momenta = Vector{Float64}[]
        for i in 1:n
            m = searchsortedlast(r.times[i],t[j]+1e-12)
            active = m>0 && !(r.escaped[i] && t[j]>=last(r.times[i])-1e-12) && t[j]<r.loss_times[i]
            p = active ? r.trajectories[i][m].-center : (Inf,Inf,Inf)
            inside = active && maximum(abs,OOT.cell_coordinates(p,c)) <= OOT.well_half_width(c)
            if inside
                push!(retained_positions,axes'*collect(p))
                push!(retained_momenta,axes'*collect(r.momentum_history[i][m]))
            end
        end
        survival[j] = count(i->r.first_site_exit[i]>t[j] && r.loss_times[i]>t[j],1:n)/n
        length(retained_positions)<5 || (widths[j,:] = 1e6.*sqrt.(mean(abs2,reduce(hcat,retained_positions);dims=2))[:])
        length(retained_momenta)<5 || (temp[j,:] = 1e6.*vec(var(reduce(hcat,retained_momenta);dims=2,corrected=false))./(c.mass*OOT.k_B))
    end
    return (;t,survival,widths,temp,displacement=1e6.*norm.(centers[grid.+1]))
end

function noise_label(result)
    if result.level === :high_reduced
        return result.tag == "frequency" ? "50 kHz cooling noise" :
               result.tag == "pointing" ? "250 / 25 µrad pointing" : "Reduced high noise"
    end
    level = uppercasefirst(string(result.level))
    return result.tag=="all" ? level : "$level · $(replace(result.tag,"_"=>" "))"
end

function plot_noise(files, output; spectra=true, log_time=false)
    results = deserialize.(files)
    fig = Figure(size=(1100,760))
    time_scale = log_time ? log10 : identity
    survival = Axis(fig[1,1],ylabel="First-exit survival",xlabel="Time (ms)",xscale=time_scale)
    width = Axis(fig[1,2],ylabel="Site-relative RMS radius (µm)",xlabel="Time (ms)",xscale=time_scale)
    temperature = Axis(fig[2,1],ylabel="Mean axis temperature (µK)",xlabel="Time (ms)",xscale=time_scale)
    displacement = Axis(fig[2,2],ylabel="Center displacement (µm)",xlabel="Time (ms)",xscale=time_scale)
    for (i,result) in enumerate(results)
        a = hasproperty(result,:cloud_curve) ? result.cloud_curve : sampled_cloud(result)
        color = Makie.wong_colors()[mod1(i,7)]
        label = noise_label(result)
        keep = log_time ? findall(>(0),a.t) : eachindex(a.t)
        times = 1e3 .* a.t[keep]
        lines!(survival,times,a.survival[keep];color,label)
        lines!(width,times,vec(sqrt.(sum(abs2,a.widths[keep,:];dims=2)));color)
        lines!(temperature,times,vec(mean(a.temp[keep,:];dims=2));color)
        lines!(displacement,times,a.displacement[keep];color,linestyle=:dash)
        if hasproperty(result,:equilibria)
            e = log_time ? filter(q->q.time>0,result.equilibria) : result.equilibria
            lines!(displacement,1e3.*getproperty.(e,:time),
                   [q.stable ? 1e6norm(q.equilibrium) : NaN for q in e];color)
        end
    end
    linkxaxes!(survival,width,temperature,displacement)
    Legend(fig[0,1:2],survival;orientation=:horizontal,tellwidth=false,framevisible=false)
    axislegend(displacement,[LineElement(color=:black), LineElement(color=:black,linestyle=:dash)],
               ["Mechanical equilibrium","Optical fringe center"];position=:rt)
    save(output,fig;px_per_unit=2)
    spectra || return
    spectral = Figure(size=(1100,700))
    sources = (
        ("Differential path (nm²/Hz)",:path,1e9,2000.,:path),
        ("Common intensity (relative²/Hz)",:power_common,1.,5000.,:power),
        ("Differential intensity (contrast²/Hz)",:power_differential,1.,5000.,:power),
        ("Pointing (µrad²/Hz)",:point,1.,2000.,:point),
        ("Cooling frequency (Hz²/Hz)",:freq,1.,5000.,:cool),
        ("Auxiliary frequency (Hz²/Hz)",:freq,1.,5000.,:aux),
        ("Polarization (deg²/Hz)",:pol,1.,500.,:pol))
    for (j,(title,key,conversion,band,amplitude)) in enumerate(sources)
        ax = Axis(spectral[(j-1)÷2+1,mod1(j,2)],xlabel="Fourier frequency (Hz)",
                  ylabel=title,yscale=log10,xscale=log10)
        any_lines = false
        for (i,result) in enumerate(results)
            d = result.diagnostics
            isnothing(d) && continue
            group = Dict(:path=>:phase,:power=>:intensity,:point=>:pointing,
                         :cool=>:frequency,:aux=>:frequency,:pol=>:polarization,:mag=>:magnetic)[amplitude]
            if startswith(result.tag,"without_")
                result.tag==string("without_",group) && continue
            elseif result.tag ∉ ("all","adverse",string(group),string(group,"_ac"))
                continue
            end
            trace,scale = if hasproperty(d,key)
                getproperty(d,key), amplitude===:power ? 1. :
                    key===:path ? conversion : getproperty(checkpoint_settings(result),amplitude)
            elseif key===:power_common && hasproperty(d,:power)
                d.power, checkpoint_settings(result).power
            else
                continue
            end
            trace = key===:freq ? trace[:,amplitude===:cool ? (1:1) : (2:2)] : trace
            spectrum = noise_spectrum(d.t,scale.*trace;fmax=band)
            y = vec(mean(spectrum.psd;dims=2))
            keep = y .> 0
            any(keep) || continue
            lines!(ax,spectrum.frequencies[keep],y[keep];color=Makie.wong_colors()[mod1(i,7)],
                   label=noise_label(result))
            any_lines = true
        end
        j==1 && any_lines && axislegend(ax)
    end
    save(splitext(output)[1]*"_spectrum.png",spectral;px_per_unit=2)
end

abspath(PROGRAM_FILE) == (@__FILE__) && plot_noise(ARGS[2:end],first(ARGS))
