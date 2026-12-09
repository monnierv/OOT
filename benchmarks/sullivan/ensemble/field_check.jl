include("ensemble.jl")
include(joinpath(@__DIR__,"..","..","..","SullivanFieldBenchmark.jl"))
import .SullivanFieldBenchmark as Field
using Printf

open(joinpath(@__DIR__,"field_check.txt"),"w") do io
    average(r)=ntuple(i->sum(quad(r,q)[1][i] for q in 1:4)/4,3)
    to_field=H/9.27e-24
    h=1e-8
    for i in 1:3
        r=ntuple(j->i==j ? h : 0.,3)
        central=to_field.*(average(r).-average(-1 .*r))./(2h)
        @printf(io,"Archive cycle-average gradient column %d, T/m: %s\n",i,string(central))
    end
    i0=(50e-6,-100e-6,75e-6)
    v=(.1,-.05,.2)
    for q in (1,2,3,4,0,-2)
        rr,a=configuration(i0,v,q,.426)
        f=ntuple(j->H*K*(rr[2j-1]-rr[2j]),3)
        println(io,"phase ",q," acceleration ",f./M," m/s², auxiliary rate ",a," Hz")
    end
    archive=readdlm(joinpath(@__DIR__,"archive_fixed_point.csv"),',',Float64;skipstart=1)
    residual=zeros(5,4)
    for i in axes(archive,1)
        q=Int(archive[i,1])
        rr,a=configuration(i0,v,q,.426)
        f=ntuple(j->H*K/M*(rr[2j-1]-rr[2j]),3)
        residual[i,:].=collect((f...,a)).-archive[i,2:5]
    end
    @assert maximum(abs,residual)<1e-7
    println(io,"Maximum archived pointwise acceleration residual in m/s² ",maximum(abs,residual[:,1:3]))
    println(io,"Maximum archived pointwise auxiliary-rate residual in Hz ",maximum(abs,residual[:,4]))
    println(io,"Physical Gaussian modes, full instantaneous power in one quad")
    opt=Field.optics(;power=2.,waist=.001,displacement=.001)
    summed=Field.field(opt,i0)
    instantaneous=ntuple(4) do i
        q=opt.modes[4i-3:4i]
        qfield=map(m->Field.mode_field(m,i0),q)
        ntuple(j->4sum(b[j] for b in qfield),3)
    end
    averaged=ntuple(j->sum(b[j] for b in instantaneous)/4,3)
    @assert maximum(abs,averaged.-summed)<1e-16
    println(io,"Instantaneous fields T ",instantaneous)
    println(io,"Cycle mean T ",averaged)
    println(io,"Saved archive synthetic gradient match yields power ",
            .426/abs(Field.analytical_gradient(opt)[3,3])*2," W for the physical 1 mm field")
    println(io,"Nominal power equivalent using archived S=50 and dipole linewidth Γs/3 ",
            8π*W^2*50*Field.HBAR*Field.C*KS^3*(GS/3)/(12π)," W")
end
