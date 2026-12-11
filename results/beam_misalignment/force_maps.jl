include(joinpath(@__DIR__,"..","..","OOTVisualizer.jl"))
using LinearAlgebra

const Scan=OOTVisualizer
const coords=range(-500.,500.;length=201)
const detuning=Scan.START_HZ
const shift=Scan.position(200.,0.)
const config=Scan.configuration()
const aligned=Matrix{NTuple{2,Float64}}(undef,length(coords),length(coords))
const shifted=similar(aligned)

BLAS.set_num_threads(1)
Threads.@threads for j in eachindex(coords)
    for i in eachindex(coords)
        r=Scan.position(coords[i],coords[j])
        data=Scan.position_data(config,r)
        shifted_angled=Scan.O.transverse_hamiltonians(
            config.angled.pairs,config.angled.alpha,r.-shift,true)
        shifted_data=merge(data,(;H_angled=shifted_angled))
        aligned[i,j]=Scan.projected_force(Scan.prepared(data,1.),detuning)
        shifted[i,j]=Scan.projected_force(Scan.prepared(shifted_data,1.),detuning)
    end
end

@assert all(f->all(isfinite,f),aligned) && all(f->all(isfinite,f),shifted)
open(joinpath(@__DIR__,"force_maps.csv"),"w") do io
    println(io,"u_um,v_um,aligned_u_N,aligned_v_N,shifted_u_N,shifted_v_N")
    for j in eachindex(coords),i in eachindex(coords)
        println(io,join((coords[i],coords[j],aligned[i,j]...,shifted[i,j]...),','))
    end
end
