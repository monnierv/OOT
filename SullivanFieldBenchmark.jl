# Auxiliary fields for Sullivan et al., Phys. Rev. A 114, L051101 (2026).
if !isdefined(@__MODULE__, :OOTPhysics)
    include("OOTPhysics.jl")
end
if !isdefined(@__MODULE__, :PolarizabilityExplorer)
    include("PolarizabilityExplorer.jl")
end

module SullivanFieldBenchmark

using LinearAlgebra, Printf, CairoMakie
import ..Atom, ..OOTPhysics as Physics, ..PolarizabilityExplorer as Polarizability

const C = Physics.C0
const HBAR = Physics.HBAR
const MU_B = Physics.MU_B
const EPS0 = Physics.EPS0
const J = 1
const LANDE = 1.035
const GAMMA = 3.00e7
const OMEGA0 = 2π * C * 100 * (34350.65 - 25068.222)
const EX = ntuple(i -> ntuple(j -> Float64(i==j),3),3)
const T_M_TO_G_CM = 100.0
const TESLA_TO_GAUSS = 1e4

# Archive ytterbium.py supplies the level separation, g_J, and line A.
# This minimal atom isolates the auxiliary E1 line benchmarked in the paper.
const YB174 = Atom.build_atom("Yb-174",0,
    [Atom.AtomicManifold(1,"6s6p ¹P₁",0,1,2,LANDE,0.,0.),
     Atom.AtomicManifold(2,"6s7s ¹S₀",0,0,0,0.,0.,0.)],
    [Atom.AtomicLine(1,1,2,OMEGA0,GAMMA,1.)];mass_kg=174*1.66053906660e-27)
const RESPONSE = Polarizability.vector_model(1,2;atom=YB174)

function mode_geometry(φ,θ)
    s,c = sincos(θ)
    p,q = sincos(φ)
    return (u=(c*q,c*p,-s),v=(-p,q,0.),k=(s*q,s*p,c))
end

function optics(;power=2.,waist=.01,displacement=.01,theta=π/4,detuning=10GAMMA)
    δs = (-detuning,detuning)
    wavelengths = map(δ -> 2π*C/(OMEGA0+δ),δs)
    response = map(λ -> Polarizability.vector_polarizability(RESPONSE,λ*1e9;
                                                            exclusion_hz=0.),wavelengths)
    frames = map(φ -> mode_geometry(φ,theta),(0.,π/2,π,3π/2))
    mode_power = power/16
    modes = [begin
        # The +u lobe is (u+i v)/√2 on the blue side in the archive phasor.
        helicity = side*sign(δs[color])
        polarization = (frame.u .+ im*helicity .* frame.v) ./ sqrt(2)
        beam = (;wavelength=wavelengths[color],powers=(mode_power,),waists=(waist,))
        (;beam,center=(side*displacement/2).*frame.u,frame.k,polarization,
          alpha=response[color],side,helicity,detuning=δs[color])
    end for frame in frames for side in (-1,1) for color in 1:2]
    return (;power,waist,displacement,theta,detuning,frames,modes,wavelengths,response)
end

function mode_field(mode,r)
    intensity = first(Physics.gaussian_at(mode.beam,1,mode.k,r.-mode.center))
    A = sqrt(intensity).*mode.polarization
    optical_spin = real.((im/2).*Physics.cross3(conj.(A),A))
    scale = mode.alpha*Physics.vector_stark_scale(J)/(MU_B*LANDE)
    return scale.*optical_spin
end

function field(opt,r)
    value = (0.,0.,0.)
    for mode in opt.modes
        value = value .+ mode_field(mode,r)
    end
    return value
end

function central_gradient(opt,h)
    return hcat([collect(field(opt,h.*e) .- field(opt,(-h).*e)) ./ (2h) for e in EX]...)
end

function peak_lobe_field(opt)
    I0 = 2*(opt.power/16)/(π*opt.waist^2)
    return -(opt.response[2]-opt.response[1])*I0/(4C*EPS0*MU_B*LANDE*J)
end

function analytical_gradient(opt)
    a,w = opt.displacement/2,opt.waist
    transverse = (8a/w^2)*exp(-2a^2/w^2)*peak_lobe_field(opt)*sin(2opt.theta)
    return Diagonal([transverse,transverse,-2transverse])
end

# Fig. 3 B_array, with z and waist in metres, and mu_B in J/T.
function archived_axial(opt,z)
    k = OMEGA0/C
    ζ = 2z*sin(opt.theta)/opt.waist
    return cos(opt.theta)*sinh(ζ)*exp(-(1+ζ^2)/2)*
        opt.power/(2MU_B*C*k^3*opt.waist^2)*(GAMMA/opt.detuning)
end

function validate(opt,io)
    numerical = central_gradient(opt,1e-6)
    analytical = analytical_gradient(opt)
    offdiag = numerical - Diagonal(diag(numerical))
    s = opt.waist/1000
    reference_slope = (archived_axial(opt,s)-archived_axial(opt,-s))/(2s)
    @assert length(opt.modes)==16 && isapprox(sum(m->m.beam.powers[1],opt.modes),opt.power)
    @assert all(m->abs(dot(m.k,m.polarization))<1e-14 &&
                   abs(norm(m.polarization)-1)<1e-14,opt.modes)
    @assert norm(field(opt,(0.,0.,0.)))<1e-16
    @assert norm(numerical-analytical)/norm(analytical)<1e-7
    @printf(io,"Resonance wavelength %.9f nm, detunings ±%.6f MHz\n",
            2π*C/OMEGA0*1e9,opt.detuning/(2π*1e6))
    @printf(io,"Mode peak intensity %.9g W/m² and power %.9g W\n",
            2(opt.power/16)/(π*opt.waist^2),opt.power/16)
    println(io,"Polarizabilities (red, blue), SI: ",opt.response)
    println(io,"B(0) (T): ",field(opt,(0.,0.,0.)))
    println(io,"Numerical G (T/m): ",numerical)
    println(io,"Analytical G (T/m): ",Matrix(analytical))
    println(io,"Numerical G (G/cm): ",T_M_TO_G_CM*numerical)
    for h in (1e-4,1e-5,1e-6,1e-7)
        @printf(io,"h = %.0e m, relative gradient error %.3g\n",h,
                norm(central_gradient(opt,h)-analytical)/norm(analytical))
    end
    @printf(io,"Max off-diagonal (G/cm): %.3g\n",maximum(abs,offdiag)*T_M_TO_G_CM)
    @printf(io,"Archived Fig. 3 axial slope %.8f G/cm\n",reference_slope*T_M_TO_G_CM)
    @printf(io,"Difference after applying archive g_J: %.3g relative\n",
            LANDE*numerical[3,3]/reference_slope-1)
    beta = (numerical[1,1]+numerical[2,2])/2
    ideal = Diagonal([beta,beta,-2beta])
    for radius in (1e-3,2e-3,5e-3,10e-3)
        vals = range(-radius,radius;length=31)
        errors = Float64[]
        for r in Iterators.product(vals,vals,vals)
            0<norm(r)<=radius || continue
            b = ideal*collect(r)
            push!(errors,norm(collect(field(opt,r))-b)/norm(b))
        end
        @printf(io,"Sphere r ≤ %.0f mm: quadrupole relative RMS %.4f%%, maximum %.4f%%\n",
            1e3radius,100sqrt(sum(abs2,errors)/length(errors)),100maximum(errors))
    end
    return ideal
end

function geometry_plot(opt,output)
    fig = Figure(size=(900,740))
    ax = Axis3(fig[1,1];xlabel="x (mm)",ylabel="y (mm)",zlabel="z (mm)",
               title="Four auxiliary quad beams",aspect=:data,azimuth=1.08,elevation=.44)
    for frame in opt.frames, side in (-1,1)
        center = side*1e3*opt.displacement/2 .* frame.u
        color = side==1 ? :royalblue : :darkorange
        endpoints = [Point3f(center .+ t .* frame.k) for t in (-23.,23.)]
        lines!(ax,endpoints;color,linewidth=2,alpha=.75)
        p = Point3f(center .+ 8 .* frame.k)
        arrows3d!(ax,[p],[Vec3f(6 .* frame.k)];color)
        scatter!(ax,[Point3f(center)];color,markersize=8)
    end
    scatter!(ax,[Point3f(0,0,0)];color=:black,markersize=9)
    Legend(fig[2,1], [LineElement(color=:royalblue),LineElement(color=:darkorange)],
        ["+u lobe · blue σ⁺, red σ⁻","−u lobe · blue σ⁻, red σ⁺"];
        orientation=:horizontal,framevisible=false,tellwidth=false)
    save(output,fig;px_per_unit=2)
end

function vector_plot(opt,output)
    fig = Figure(size=(890,750))
    ax = Axis3(fig[1,1];xlabel="x (mm)",ylabel="y (mm)",zlabel="z (mm)",
        title="Three-dimensional fictitious magnetic field",aspect=:data,
        azimuth=1.04,elevation=.42)
    xs = range(-4e-3,4e-3;length=5)
    origins = Point3f[]
    velocities = Vec3f[]
    norms = Float64[]
    for r in Iterators.product(xs,xs,xs)
        b = TESLA_TO_GAUSS.*field(opt,r)
        norm(b)>1e-10 || continue
        push!(origins,Point3f(1e3.*r))
        push!(velocities,Vec3f(0.44 .* b))
        push!(norms,norm(b))
    end
    arrows = arrows3d!(ax,origins,velocities;color=norms,colormap=:viridis)
    Colorbar(fig[1,2],arrows;label="|B| (G)")
    save(output,fig;px_per_unit=2)
end

function planes_plot(opt,output)
    fig = Figure(size=(1300,465))
    xy = range(-12.,12.;length=151)
    xyq = range(-10.,10.;length=13)
    axes = ((1,2),(1,3),(2,3))
    labels = ("x","y","z")
    extent = maximum(norm(field(opt,ntuple(k->k==i ? 1e-3*x : k==j ? 1e-3*y : 0.,3)))
        for (i,j) in axes for x in xy for y in xy) * TESLA_TO_GAUSS
    last_hm = nothing
    for (col,(i,j)) in enumerate(axes)
        ax = Axis(fig[1,col];xlabel="$(labels[i]) (mm)",ylabel="$(labels[j]) (mm)",
                  title=labels[i]*labels[j]*" plane",aspect=DataAspect())
        slice(x,y) = field(opt,ntuple(k->k==i ? 1e-3*x : k==j ? 1e-3*y : 0.,3))
        values = [TESLA_TO_GAUSS*norm(slice(x,y)) for x in xy, y in xy]
        last_hm = heatmap!(ax,xy,xy,values;colorrange=(0.,extent),colormap=:viridis)
        origins = Point2f[]
        arrows = Vec2f[]
        for x in xyq, y in xyq
            b = slice(x,y)
            v = (b[i],b[j])
            norm(v)>1e-14 || continue
            push!(origins,Point2f(x,y))
            push!(arrows,Vec2f(1.15.*v./norm(v)))
        end
        arrows2d!(ax,origins,arrows;color=:white)
        limits!(ax,-12,12,-12,12)
    end
    Colorbar(fig[1,4],last_hm;label="|B| (G)")
    save(output,fig;px_per_unit=2)
end

function axes_plot(opt,ideal,output)
    fig = Figure(size=(1250,490))
    xs = range(-15.,15.;length=401)
    names = ("x","y","z")
    colors = Makie.wong_colors()[1:3]
    for j in 1:3
        ax = Axis(fig[1,j];xlabel="$(names[j]) (mm)",ylabel=j==1 ? "Signed field (G)" : "",
            title="Along $(names[j])",limits=(nothing,nothing,nothing,nothing))
        data = [TESLA_TO_GAUSS.*field(opt,(1e-3x).*EX[j]) for x in xs]
        for i in 1:3
            lines!(ax,xs,getindex.(data,i);color=colors[i])
        end
        lines!(ax,xs,TESLA_TO_GAUSS*1e-3*ideal[j,j].*xs;
            color=:black,linestyle=:dash,linewidth=2)
    end
    handles = [LineElement(color=color) for color in colors]
    push!(handles,LineElement(color=:black,linestyle=:dash))
    Legend(fig[2,1:3],handles,["Bₓ","Bᵧ","B_z","Ideal matched quadrupole"];
           orientation=:horizontal,tellwidth=false,framevisible=false)
    save(output,fig;px_per_unit=2)
end

function main(output=joinpath(@__DIR__,"figures","sullivan_field"))
    mkpath(output)
    opt = optics()
    ideal = open(joinpath(output,"validation.txt"),"w") do io
        validate(opt,io)
    end
    print(read(joinpath(output,"validation.txt"),String))
    geometry_plot(opt,joinpath(output,"beam_geometry.png"))
    vector_plot(opt,joinpath(output,"field_vectors.png"))
    planes_plot(opt,joinpath(output,"field_planes.png"))
    axes_plot(opt,ideal,joinpath(output,"field_axes_and_quadrupole.png"))
end

end

if abspath(PROGRAM_FILE) == (@__FILE__)
    SullivanFieldBenchmark.main(ARGS...)
end
