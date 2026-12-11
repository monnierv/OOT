include("OOTNoiseStudy.jl")

function exponential_diagnostic(exits,horizons;rng=Xoshiro(2718),replicates=999)
    function score(times)
        observed = times .<= horizons
        durations = min.(times,horizons)
        n = count(observed)
        n==0 && return (Inf,0.)
        lifetime = sum(durations)/n
        survival = 1.
        distance = 0.
        for t in sort(unique(durations[observed]))
            expected = exp(-t/lifetime)
            distance = max(distance,abs(survival-expected))
            survival *= 1-count(i->observed[i] && durations[i]==t,eachindex(times))/
                          count(>=(t),durations)
            distance = max(distance,abs(survival-expected))
        end
        return lifetime,distance
    end
    tau_hat,observed_distance = score(exits)
    isfinite(tau_hat) && tau_hat>0 || return nothing
    draws = [score(tau_hat.*randexp(rng,length(exits)))[2] for _ in 1:replicates]
    return (;lifetime=tau_hat,p=(1+count(>=(observed_distance),draws))/(replicates+1))
end

function summarize_spectra(result)
    d = result.diagnostics
    isnothing(d) && return
    settings = checkpoint_settings(result)
    intensity = hasproperty(d,:power_common) ?
        ((:intensity,"common relative power",d.power_common),
         (:intensity,"differential power contrast",d.power_differential)) :
        ((:intensity,"relative power",settings.power .* d.power),)
    eom = hasproperty(d,:eom_phase) ? ((:phase,"EOM phase (rad)",d.eom_phase),) : ()
    specs = (
        eom...,
        (:phase, "path (nm)", 1e9 .* d.path),
        intensity...,
        (:pointing, "pointing (µrad)", settings.point .* d.point),
        (:frequency, "master frequencies (Hz)", d.freq .* [settings.cool settings.aux]),
        (:polarization, "polarization (°)", settings.pol .* d.pol))
    for (group,label,trace) in specs
        tag = result.tag
        enabled = tag in ("all","adverse",string(group),string(group,"_ac")) ||
                  startswith(tag,"without_") && tag!=string("without_",group)
        enabled || continue
        values = vec(std(trace;dims=1,corrected=false))
        println(label," measured RMS by channel: ",round.(values;sigdigits=4))
        correlations = cor(trace)
        n = size(correlations,1)
        if n>1 && all(isfinite,correlations)
            average = (sum(correlations)-n)/(n*(n-1))
            @printf("mean off-diagonal correlation %.3f\n",average)
        end
    end
end

function summarize_checkpoints(directory)
    for path in sort(readdir(directory;join=true))
        endswith(path,".jls") || continue
        x = deserialize(path)
        (;r,stats) = x
        println(basename(path), "\n",stats)
        summarize_spectra(x)
        if hasproperty(x,:equilibria)
            stable = filter(e->e.stable,x.equilibria)
            println("stable equilibria: ",length(stable),"/",length(x.equilibria))
            if !isempty(stable)
                @printf("stable-equilibrium lab RMS %.3g µm, equilibrium–fringe RMS %.3g µm\n",
                    1e6sqrt(mean(e->sum(abs2,e.equilibrium),stable)),
                    1e6sqrt(mean(e->sum(abs2,e.equilibrium.-e.fringe),stable)))
                println("mean stiffness (N/m): ",mean(getproperty.(stable,:stiffness)))
                if last(x.equilibria).stable
                    ids = findall(r.endpoint_containment)
                    if !isempty(ids)
                        eq = last(x.equilibria).equilibrium
                        widths = sqrt.(mean(abs2,reduce(hcat,[x.axes'*collect(r.positions[i].-eq) for i in ids]);dims=2))
                        println("final equilibrium-relative principal widths (µm): ",vec(1e6.*widths))
                    end
                end
            end
        end
        exits = r.first_site_exit
        horizons = min.(r.duration,r.loss_times)
        exposure = sum(min.(exits,horizons))
        observed = exits .<= horizons
        # Compare early and late hazard. A strong transient is evidence against
        # fitting one memoryless lifetime over the full record.
        midpoint = r.duration/2
        early_exposure = sum(min.(exits,horizons,midpoint))
        early = count(observed .& (exits .<= midpoint))
        late = count(observed)-early
        late_exposure = exposure-early_exposure
        @printf("first-exit exposure %.4g atom-s; early/late events %d/%d, exposure %.4g/%.4g atom-s\n",
                exposure,early,late,early_exposure,late_exposure)
        n = count(observed)
        if n==0 && exposure>0
            @printf("constant-hazard 95%% lifetime lower bound %.3g s\n",exposure/(-log(.05)))
        elseif n>=10
            fit = exponential_diagnostic(exits,horizons)
            if !isnothing(fit)
                @printf("parametric bootstrap exponential goodness-of-fit p=%.3f\n",fit.p)
                if fit.p>=0.05
                    τ = fit.lifetime
                    ci = τ .* exp.((-1.96,1.96)./sqrt(n))
                    @printf("effective lifetime %.3g s (approx. 95%% CI %.3g–%.3g s)\n",τ,ci...)
                    @printf("effective first-exit rate %.3g /s (approx. 95%% CI %.3g–%.3g /s)\n",inv(τ),inv(ci[2]),inv(ci[1]))
                end
            end
        end
        println()
    end
end

abspath(PROGRAM_FILE) == (@__FILE__) && summarize_checkpoints(first(ARGS))
