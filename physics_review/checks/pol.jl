include(joinpath(@__DIR__,"..","..","Atom.jl"))
include(joinpath(@__DIR__,"..","..","OpticalPhysics.jl"))
include(joinpath(@__DIR__,"..","..","PolarizabilityExplorer.jl"))
using .PolarizabilityExplorer, .Atom
const AU = 1.648777274e-41
g = polarizability_model(1,1); e = polarizability_model(3,3)
for λ in (1000.0, 1479.734, 1479.7, 1388.0, 1540.0)
    a = polarizabilities(e, λ); b = polarizabilities(g, λ)
    println("λ=$λ  excited: αs=$(a.scalar/AU) αv=$(a.vector/AU) αt=$(a.tensor/AU) ;  ground: αs=$(b.scalar/AU) αv=$(b.vector/AU)  Δαs=$((a.scalar-b.scalar)/AU)")
end
# cross-check vector & tensor by direct sigma+/sigma-/pi sums for m=F
println("pi check m=3/2 vs αs+αt at 1479.734: ", pi_polarizability(e,3//2,1479.734)/AU, "  ", (polarizabilities(e,1479.734).scalar+polarizabilities(e,1479.734).tensor)/AU)
println("pi check m=1/2 vs αs-αt: ", pi_polarizability(e,1//2,1479.734)/AU, "  ", (polarizabilities(e,1479.734).scalar-polarizabilities(e,1479.734).tensor)/AU)
for t in e.terms; println(t.label, "  λ=", 2π*299792458/abs(t.omega)*1e9, " nm  d2/ea0^2=", t.d2/(1.602176634e-19*5.29177210903e-11)^2); end
for t in g.terms; println(t.label, "  λ=", 2π*299792458/abs(t.omega)*1e9, " nm  d2/ea0^2=", t.d2/(1.602176634e-19*5.29177210903e-11)^2); end
