include("study.jl")
vstep=0.02
for mode in ("combined","control")
    input=joinpath(@__DIR__,"retention_"*mode*".jls")
    setting=deserialize(input).config
    c=config(:retention,setting.a,setting.d,setting.bare)
    optical=map(load_positions(:retention)) do r
        H=OOT.local_stark_hamiltonians(r,c.trap)
        energies=map(h->eigvals(Hermitian(h)),H)
        δ=setting.bare .- (energies[2].-energies[1]')./(2π*1000)
        radial=Tuple(normalize(collect(r)))
        fplus=force(c,r,vstep.*radial)
        fminus=force(c,r,-vstep.*radial)
        β=-dot(fplus.-fminus,radial)/(2vstep)
        scalar=setting.bare-real(tr(H[2])/4-tr(H[1])/2)/(2π*1000)
        (;β,scalar,blue=maximum(δ)>0)
    end
    println(mode," radial damping range (kg/s) ",extrema(getproperty.(optical,:β)),
        ", negative radial damping positions ",count(p->p.β<0,optical),
        ", scalar-corrected detuning range (kHz) ",extrema(getproperty.(optical,:scalar)),
        ", positions with at least one blue dressed Bohr frequency ",count(p->p.blue,optical))
end
