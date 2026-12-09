include(joinpath(@__DIR__,"..","..","..","SullivanPhaseSpaceBenchmark.jl"))

module SullivanAccelerationComparison

using CairoMakie, DelimitedFiles, LinearAlgebra, Printf, Statistics
import ..SullivanPhaseSpaceBenchmark as Benchmark

const F = Benchmark.Field
const CASES = ("OOT","MOT")

zero_velocity(z,b) = F.LANDE*F.MU_B*b(z)/(F.HBAR*Benchmark.COOLING_K)

function central_coefficients(b)
    h,dv = 1e-6,1e-4
    a(z,v) = Benchmark.acceleration(z,v,b)
    return (-(a(h,0.)-a(-h,0.))/(2h), -(a(0.,dv)-a(0.,-dv))/(2dv))
end

function figure(d,z,v,reference,computed,residual,roots,reference_roots)
    fig = Figure(size=(1390,705))
    map_colors = cgrad([:blue,:white,:red])
    delta_max = maximum(maximum(abs,x) for x in residual)
    delta_max = iszero(delta_max) ? 1. : delta_max
    heat,delta = nothing,nothing
    for row in 1:2
        for col in 1:3
            label = ("Archived calculation","Julia calculation","Julia − archive")[col]
            ax = Axis(fig[row,col];title="$(CASES[row]) · $label",
                 xlabel=row==2 ? "Normalized position z/w" : "",
                 ylabel=col==1 ? "Axial velocity (m/s)" : "",xticks=-2:2,yticks=-20:10:20)
            if col<3
                a = col==1 ? reference[row] : computed[row]
                heat = heatmap!(ax,z,v,a./1e3;colormap=map_colors,colorrange=(-4,4))
                lines!(ax,z,col==1 ? reference_roots[:,row] : roots[:,row];color=:black,linewidth=1.6)
            else
                delta = heatmap!(ax,z,v,residual[row];colormap=:balance,colorrange=(-delta_max,delta_max))
                lines!(ax,z,roots[:,row];color=:black,linestyle=:dash,linewidth=1.2)
            end
            limits!(ax,first(z),last(z),first(v),last(v))
        end
    end
    Colorbar(fig[1:2,4],heat;label="Acceleration (10³ m/s²)",ticks=-4:2:4)
    Colorbar(fig[1:2,5],delta;label="Residual (m/s²)")
    save(joinpath(d,"acceleration_comparison.png"),fig;px_per_unit=2)
end

function main(d=@__DIR__)
    raw = readdlm(joinpath(d,"archive_map.csv"),',',Float64;skipstart=1)
    z,v = unique(raw[:,1]),unique(raw[:,2])
    reference = ntuple(j->permutedims(reshape(raw[:,j+2],length(v),length(z))),2)
    raw_roots = readdlm(joinpath(d,"archive_zero.csv"),',',Float64;skipstart=1)
    @assert raw_roots[:,1]==z
    reference_roots = raw_roots[:,2:3]
    reference_coefficients = readdlm(joinpath(d,"archive_derivatives.csv"),',',Float64;skipstart=1)
    models = Benchmark.archive_optics()
    fields = (models.oot,models.mot)
    computed = map(b->[Benchmark.acceleration(x*Benchmark.W,u,b) for x in z,u in v],fields)
    residual = computed .- reference
    roots = [zero_velocity(x*Benchmark.W,b) for x in z,b in fields]
    flat(a) = vec(permutedims(a))
    open(joinpath(d,"comparison_map.csv"),"w") do io
        println(io,"z_over_w,v_m_s,archive_oot_m_s2,archive_mot_m_s2,julia_oot_m_s2,julia_mot_m_s2,residual_oot_m_s2,residual_mot_m_s2")
        writedlm(io,hcat(raw,flat.(computed)...,flat.(residual)...),',')
    end
    open(joinpath(d,"comparison_zero.csv"),"w") do io
        println(io,"z_over_w,archive_oot_m_s,archive_mot_m_s,julia_oot_m_s,julia_mot_m_s")
        writedlm(io,hcat(raw_roots,roots),',')
    end
    open(joinpath(d,"comparison.txt"),"w") do io
        @printf(io,"Grid %d×%d, z/w [%g, %g], v [%.9g, %.9g] m/s\n",
            length(z),length(v),first(z),last(z),first(v),last(v))
        @printf(io,"Auxiliary power %.9f W, matched axial gradient %.9f G/cm\n",
            models.opt.power,100models.slope)
        for j in 1:2
            a,p,err = reference[j],computed[j],residual[j]
            peak = maximum(abs,a)
            κ,β = central_coefficients(fields[j])
            println(io,CASES[j])
            @printf(io,"  Peak |a|, Julia %.9f, archive %.9f m/s²\n",maximum(abs,p),peak)
            @printf(io,"  Map residual RMS %.9g, max %.9g m/s², peak-normalized max %.9g\n",
                sqrt(mean(abs2,err)),maximum(abs,err),maximum(abs,err)/peak)
            @printf(io,"  Zero contour max |Δv| %.9g m/s\n",
                maximum(abs,roots[:,j]-reference_roots[:,j]))
            @printf(io,"  Restoring per mass, Julia %.9g, archive %.9g s⁻²\n",κ,reference_coefficients[j,1])
            @printf(io,"  Damping per mass, Julia %.9g, archive %.9g s⁻¹\n",β,reference_coefficients[j,2])
            @printf(io,"  Restoring %.9g N/m, damping %.9g kg/s\n",κ*Benchmark.MASS,β*Benchmark.MASS)
        end
    end
    figure(d,z,v,reference,computed,residual,roots,reference_roots)
    print(read(joinpath(d,"comparison.txt"),String))
end

end

if abspath(PROGRAM_FILE)==(@__FILE__)
    SullivanAccelerationComparison.main(ARGS...)
end
