include(joinpath(@__DIR__, "..", "..", "..", "SullivanPhaseSpaceBenchmark.jl"))

using CairoMakie, DelimitedFiles, Printf, Statistics
import .SullivanPhaseSpaceBenchmark as Phase
const Field = Phase.Field

const Δ = 10Field.GAMMA
const SAT = 0.1
const HA = 1.054e-34
const CA = 2.997e8
const KBA = 1.38e-23
const KB = 1.380649e-23
const KS = Field.OMEGA0 / Field.C
const KC = Phase.COOLING_K
const Γ = Phase.COOLING_GAMMA
const MASS = Phase.MASS

# Opposite axial photon momenta, stationary atom, uniform six-beam saturation.
# x is the positive Zeeman angular shift divided by the cooling linewidth.
function force(x, ħ)
    base = 2 + 6SAT + 4x*x
    return ħ*KC*Γ*SAT/2 * 8x / (base*base - 16x*x)
end

function heating(p,w,δ,c,kb)
    # Archived recoil-diffusion estimate with linewidth and detuning in rad/s.
    return 1e3 * 3p/(2kb*c*KS*KC^2*w^2) * (Field.GAMMA/δ)^2
end

function shape(w,n; physical, span=10.)
    z = range(0,span*w;length=n)
    optics = Field.optics(;power=1.,waist=w,displacement=w,detuning=Δ)
    if physical
        x = [abs(Field.field(optics,(0.,0.,zz))[3])*Field.LANDE*Field.MU_B/(Field.HBAR*Γ) for zz in z]
        slope = abs(Field.analytical_gradient(optics)[3,3])*100
    else
        # Fig. 3 uses g=1, rounded c and ħ, and a forward difference at z[2].
        b = [Field.archived_axial(optics,zz)*Field.C/CA for zz in z]
        x = b .* (Field.MU_B/(HA*Γ))
        slope = 100b[2]/z[2]
    end
    return (;z,x,slope)
end

function observables(p,w,profile;physical)
    ħ,kb,c = physical ? (Field.HBAR,KB,Field.C) : (HA,KBA,CA)
    f = force.(p .* profile.x, ħ)
    work = sum(f)
    if physical
        work -= (first(f)+last(f))/2
    end
    return (p*profile.slope, maximum(f)/MASS,
            1e3work*step(profile.z)/kb, heating(p,w,Δ,c,kb))
end

function golden_maximum(f,lo,hi;tol=1e-10)
    ratio = (sqrt(5)-1)/2
    while hi-lo>tol
        left,right = hi-ratio*(hi-lo),lo+ratio*(hi-lo)
        if f(left)<f(right)
            lo=left
        else
            hi=right
        end
    end
    return (lo+hi)/2
end

function diagnostics(path)
    open(path,"w") do io
        for n in (251,1000,4001,16001)
            prof=shape(.01,n;physical=true)
            @printf(io,"Nominal P=2 W, N=%d: %s\n",n,string(observables(2.,.01,prof;physical=true)))
        end
        for span in (4.,6.,10.,14.)
            prof=shape(.01,round(Int,1600span)+1;physical=true,span)
            @printf(io,"Nominal support %.0f w: %s\n",span,string(observables(2.,.01,prof;physical=true)))
        end
        println(io,"Optima, q=P*(1 cm/w)^2 in W")
        for physical in (false,true)
            prof=shape(.01,8001;physical)
            ħ=physical ? Field.HBAR : HA
            integral(q)=sum(force.(q .* prof.x,ħ))*step(prof.z)
            q_power=exp(golden_maximum(l->integral(exp(l))/sqrt(exp(l)),-6.,8.))
            q_waist=exp(golden_maximum(l->integral(exp(l)),-6.,8.))
            a=2+6SAT
            xpeak=sqrt((-(8a-16)+sqrt((8a-16)^2+192a*a))/96)
            q_acc=xpeak/maximum(prof.x)
            @printf(io,"%s: depth at fixed P q=%.8f, depth at fixed w q=%.8f, first acceleration maximum q=%.8f; a_max=%.8f m/s²\n",
                     physical ? "Physical 3D" : "Archive",q_power,q_waist,q_acc,force(xpeak,ħ)/MASS)
            @printf(io,"  optimal waist at 2 W %.8f cm; depth on plotted q=2 line relative to maximum at fixed P %.8f\n",
                     sqrt(2/q_power),(integral(2)/sqrt(2))/(integral(q_power)/sqrt(q_power)))
        end
        println(io,"Fixed gradient sweep: waist_cm, |Δ|/Γs, required_W, ratio_to_linear_detuning_cubic_waist_prediction, peak single-mode s_aux, s_aux*Γs²/(4Δ²)")
        nominal=abs(Field.analytical_gradient(Field.optics(;power=2.))[3,3])
        for w in (.01*10^-1.5,.001,.01,.01*sqrt(10.)), d in (1.,3.,10.,30.,100.,1000.,1e5,1e7)
            opt=Field.optics(;power=1.,waist=w,displacement=w,detuning=d*Field.GAMMA)
            p=nominal/abs(Field.analytical_gradient(opt)[3,3])
            predicted=2*(w/.01)^3*d/10
            intensity=p/(8π*w*w)
            isat=Field.HBAR*Field.C*KS^3*Field.GAMMA/(12π)
            sat=intensity/isat
            @printf(io,"%.8g, %.8g, %.8g, %.10g, %.8g, %.8g\n",100w,d,p,p/predicted,sat,sat/(4d*d))
        end
        println(io,"Log slopes from validated field, varied one parameter at a time")
        for (name,lo,hi,model) in (
                ("P",1e-4,100.,p->Field.optics(;power=p)),
                ("w",.01*10^-1.5,.01*sqrt(10.),w->Field.optics(;waist=w,displacement=w)),
                ("|Δ|",3Field.GAMMA,1000Field.GAMMA,δ->Field.optics(;detuning=δ)))
            grad(v)=abs(Field.central_gradient(model(v),1e-7)[3,3])
            @printf(io,"%s: %.10f\n",name,log(grad(hi)/grad(lo))/log(hi/lo))
        end
        println(io,"Finite-difference gradient check, full Gaussian field")
        opt=Field.optics()
        for h in (1e-4,1e-5,1e-6,1e-7)
            g=Field.central_gradient(opt,h)[3,3]
            @printf(io,"h=%.1g m, Gzz=%+.10f G/cm, relative error %.3g\n",h,100g,abs(100g/(100Field.analytical_gradient(opt)[3,3])-1))
        end
    end
end

const LABELS = ("Axial gradient (G/cm)", "Peak acceleration (m/s²)", "Effective depth (mK)", "Temperature increase (mK)")
const LEVELS = ([.1,1.,10.,100.,1000.],[1.,10.,100.,1000.,10000.],[1.,10.,100.,1000.],[.001,.1,10.,.75])

function plot_comparison(dir,p,w,ref,repro,physical,q_opt)
    fig=Figure(size=(1200,930))
    figres=Figure(size=(1200,930))
    for j in 1:4
        row,col = divrem(j-1,2) .+ (1,1)
        ax=Axis(fig[row,2col-1];title=LABELS[j],xlabel="Auxiliary power (W)",ylabel="Waist (cm)",xscale=log10,yscale=log10)
        ar=Axis(figres[row,2col-1];title=LABELS[j],xlabel="Auxiliary power (W)",ylabel="Waist (cm)",xscale=log10,yscale=log10)
        hm=heatmap!(ax,p,100w,physical[j];colorscale=log10)
        limits!(ax,first(p),last(p),100first(w),100last(w))
        contour!(ax,p,100w,ref[j];levels=sort(LEVELS[j]),color=:white,linewidth=1.5,linestyle=:dash)
        contour!(ax,p,100w,physical[j];levels=sort(LEVELS[j]),color=:black,linewidth=.9)
        lines!(ax,p,sqrt.(p./2);color=:orangered,linestyle=:dot,linewidth=2)
        lines!(ax,p,sqrt.(p./q_opt);color=:cyan,linestyle=:dashdot,linewidth=2)
        scatter!(ax,[2.],[1.];color=:orangered,marker=:diamond,markersize=11)
        Colorbar(fig[row,2col],hm)
        resid=100 .* (physical[j]./ref[j].-1)
        lim=max(maximum(abs,resid),1e-8)
        rm=heatmap!(ar,p,100w,resid;colormap=:balance,colorrange=(-lim,lim))
        limits!(ar,first(p),last(p),100first(w),100last(w))
        Colorbar(figres[row,2col],rm;label="Physical − archive (%)")
    end
    Label(fig[3,1:4],"White dashed: archive contours   ·   Black: physical contours   ·   Red dotted: archive guide   ·   Cyan: depth optimum";tellwidth=false)
    save(joinpath(dir,"comparison.png"),fig;px_per_unit=2)
    save(joinpath(dir,"residuals.png"),figres;px_per_unit=2)
    matching = Figure(size=(1200,930))
    for j in 1:4
        row,col = divrem(j-1,2) .+ (1,1)
        ax=Axis(matching[row,2col-1];title=LABELS[j],xlabel="Auxiliary power (W)",ylabel="Waist (cm)",xscale=log10,yscale=log10)
        h=heatmap!(ax,p,100w,repro[j];colorscale=log10)
        contour!(ax,p,100w,ref[j];levels=sort(LEVELS[j]),color=:white,linewidth=2)
        contour!(ax,p,100w,repro[j];levels=sort(LEVELS[j]),color=:black,linestyle=:dash,linewidth=1)
        lines!(ax,p,sqrt.(p./2);color=:orangered,linestyle=:dot,linewidth=2)
        scatter!(ax,[2.],[1.];color=:orangered,marker=:diamond,markersize=11)
        limits!(ax,first(p),last(p),100first(w),100last(w))
        Colorbar(matching[row,2col],h)
    end
    Label(matching[3,1:4],"White: archived contours   ·   Black dashed: independent Julia contours   ·   Red dotted: archived reference line";tellwidth=false)
    save(joinpath(dir,"archive_reproduction.png"),matching;px_per_unit=2)
end

function main(dir=@__DIR__)
    data=readdlm(joinpath(dir,"archive_grid.csv"),',',Float64;skipstart=1)
    p,w=unique(data[:,1]),unique(data[:,2])
    @assert size(data,1)==2500
    ref=ntuple(i->permutedims(reshape(data[:,i+2],length(w),length(p))),4)
    repro=ntuple(_->zeros(length(p),length(w)),4)
    physical=deepcopy(repro)
    for (j,waist) in enumerate(w)
        archive_shape=shape(waist,1000;physical=false)
        physical_shape=shape(waist,4001;physical=true)
        for (i,power) in enumerate(p)
            for (maps,profile,phys) in ((repro,archive_shape,false),(physical,physical_shape,true))
                vals=observables(power,waist,profile;physical=phys)
                for k in 1:4
                    maps[k][i,j]=vals[k]
                end
            end
        end
    end
    open(joinpath(dir,"comparison_grid.csv"),"w") do io
        println(io,"power_W,waist_m,archive_beta_G_cm,archive_acc_m_s2,archive_depth_mK,archive_heating_mK,julia_beta_G_cm,julia_acc_m_s2,julia_depth_mK,julia_heating_mK,physical_beta_G_cm,physical_acc_m_s2,physical_depth_mK,physical_heating_mK")
        for i in eachindex(p),j in eachindex(w)
            println(io,join((p[i],w[j],(m[i,j] for group in (ref,repro,physical) for m in group)...),','))
        end
    end
    diagnostics(joinpath(dir,"scaling.txt"))
    open(joinpath(dir,"errors.txt"),"w") do io
        for (name,group) in (("Julia archive conventions",repro),("Finite-Rayleigh field and SI constants",physical))
            println(io,name)
            for j in 1:4
                r=group[j]./ref[j].-1
                @printf(io,"%s: max absolute relative %.8g; RMS relative %.8g; signed range [%.8g, %.8g]\n",
                        LABELS[j],maximum(abs,r),sqrt(mean(abs2,r)),minimum(r),maximum(r))
            end
        end
    end
    @assert all(maximum(abs,repro[i]./ref[i].-1)<1e-7 for i in 1:4)
    profile=shape(.01,8001;physical=true)
    objective(l)=sum(force.(exp(l) .* profile.x,Field.HBAR))/exp(l/2)
    q_opt=exp(golden_maximum(objective,-6.,8.))
    plot_comparison(dir,p,w,ref,repro,physical,q_opt)
end

abspath(PROGRAM_FILE)==(@__FILE__) && main()
