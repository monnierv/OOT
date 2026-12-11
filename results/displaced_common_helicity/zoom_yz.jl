include("study.jl")

d=diagnose(nothing,ANGLED)
@assert d.stable
width=isempty(ARGS) ? 80 : parse(Int,first(ARGS))
unit=length(ARGS)<2 ? "nm" : ARGS[2]
scale=unit=="nm" ? 1e-9 : unit=="um" ? 1e-6 : error("use nm or um")
grating="grating" in ARGS
u,v = grating ? (P.to_cooling_frame((1.,0.,0.)),P.to_cooling_frame((0.,1.,1.))./sqrt(2)) :
                (AX[2],AX[3])
plane = grating ? "grating" : "yz"
xy=range(-width/2,width/2;length=2width+1)
samples=Matrix{NTuple{2,Float64}}(undef,length(xy),length(xy))
Threads.@threads for j in eachindex(xy)
    for i in eachindex(xy)
        f=d.f(d.r .+ scale.*(xy[i].*u .+ xy[j].*v))
        samples[i,j]=(dot(f,u),dot(f,v))
    end
end
open(joinpath(@__DIR__,"angled_$(plane)_$(width)$(unit).csv"),"w") do io
    println(io,"y_$(unit),z_$(unit),Fy_N,Fz_N")
    for j in eachindex(xy),i in eachindex(xy)
        println(io,join((xy[i],xy[j],samples[i,j]...),','))
    end
end
