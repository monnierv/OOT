include(joinpath(@__DIR__,"..","displaced_stability","study.jl"))

const ANGLED = V.model(;waist=100e-6)
const DISPLACED = V.model(;waist=500e-6,separation=200e-6,power=.206)
const TARGET_HZ = -130e3
const MASKS = [(Bool(mask & (1<<(i-1)) != 0) for i in 1:3) |> Tuple for mask in 0:7]
const MASS = NOMINAL.mass
const TYPES = ("angled","displaced","combined")

function shifted(m,mask)
    pairs = map(m.pairs,mask) do p,flip
        b = p.beam
        bp = P.BeamPair(;b.wavelength,b.powers,b.waists,b.half_angle,phase=b.phase+π*flip,
                        b.center,b.orientation,b.p_forward,b.matched)
        P.MirroredBeamPair(bp,p.grating,p.propagation,p.center,p.perturbation)
    end
    return merge(m,(;pairs))
end

function tuning(d,a)
    scalar(m,g) = isnothing(m) ? 0. :
        V.sample(m,ORIGIN,g,2).scalar_Hz-V.sample(m,ORIGIN,g,1).scalar_Hz
    δ = TARGET_HZ+scalar(d,:displaced)+scalar(a,:angled)
    return δ,cooling(δ,INITIAL_HELICITIES)
end

make_force(d,a,c) = (r,v=ORIGIN)->collect(V.stationary_force(d,c,Tuple(r),Tuple(v);angled=a))

function matrices(f,r;dx=DX,dv=DV)
    J = hcat([(f(r.+dx.*a)-f(r.-dx.*a))/(2dx) for a in AX]...)
    D = -hcat([(f(r,dv.*a)-f(r,-dv.*a))/(2dv) for a in AX]...)
    return J,D
end

function diagnose(d,a)
    bare,c=tuning(d,a)
    f=make_force(d,a,c)
    r=zeros(3)
    for _ in 1:12
        value=f(r)
        norm(value)<1e-29 && break
        J,_=matrices(f,r)
        minimum(svdvals(J))>1e-22 || break
        step=J\value
        norm(step)>15e-6 && (step .*=15e-6/norm(step))
        r .-= step
        norm(r)>40e-6 && break
    end
    root=norm(r)<=40e-6 && norm(f(r))<1e-28
    J,D=matrices(f,r)
    dyn=[zeros(3,3) Matrix{Float64}(I,3,3); J/MASS -D/MASS]
    modes=eigvals(dyn)
    stiffness=eigvals(Symmetric(-(J+J')/2))
    damping=eigvals(Symmetric((D+D')/2))
    stable=root && maximum(real,modes)<0 && minimum(stiffness)>0 && minimum(damping)>0
    return (;bare,f,r,J,D,modes,stiffness,damping,root,stable,residual=norm(f(r)))
end

function row(d)
    return (d.root,d.stable,maximum(real,d.modes),minimum(d.stiffness),minimum(d.damping),d.bare,d.residual)
end

function detailed_dict(d)
    return Dict("bare_detuning_Hz"=>d.bare,"central_scalar_corrected_Hz"=>TARGET_HZ,"equilibrium_um"=>1e6.*d.r,
        "force_residual_N"=>d.residual,"force_Jacobian_N_per_m"=>map(collect,eachrow(d.J)),
        "damping_kg_per_s"=>map(collect,eachrow(d.D)),"stiffness_eigenvalues_N_per_m"=>d.stiffness,
        "damping_eigenvalues_kg_per_s"=>d.damping,
        "mechanical_eigenvalues_real_per_s"=>real.(d.modes),"mechanical_eigenvalues_imag_per_s"=>imag.(d.modes),
        "stable"=>d.stable)
end

function write_details(selected)
    grid=range(-200.,200.;length=81)
    open(joinpath(@__DIR__,"force_maps.csv"),"w") do io
        println(io,"geometry,plane,u_um,v_um,Fu_N,Fv_N,normal_N")
        for (tag,d) in zip(TYPES,selected), (u,v,w) in ((1,2,3),(1,3,2),(2,3,1))
            F=Matrix{Vector{Float64}}(undef,length(grid),length(grid))
            Threads.@threads for j in eachindex(grid)
                for i in eachindex(grid)
                    r=d.r.+1e-6.*(grid[i].*AX[u].+grid[j].*AX[v])
                    F[i,j]=d.f(r)
                end
            end
            for j in eachindex(grid),i in eachindex(grid)
                f=F[i,j]
                println(io,join((tag,V.AXIS_NAMES[u]*V.AXIS_NAMES[v],grid[i],grid[j],f[u],f[v],f[w]),','))
            end
        end
    end
    open(joinpath(@__DIR__,"radial.csv"),"w") do io
        println(io,"geometry,radius_um,directions,inward_fraction,inward_and_damped_fraction,minimum_radial_restoring_N,median_radial_restoring_N")
        dirs = vcat(DIRECTIONS,map(1:96) do i
            z=1-2*(i-.5)/96; φ=π*(3-sqrt(5))*i; t=sqrt(1-z^2)
            [t*cos(φ),t*sin(φ),z]
        end)
        for (tag,d) in zip(TYPES,selected), μ in 5:5:250
            radial=map(dirs) do n
                r=d.r.+1e-6μ.*n
                restoring=-dot(d.f(r),n)
                drag=-dot(d.f(r,DV.*n)-d.f(r,-DV.*n),n)/(2DV)
                (restoring,drag)
            end
            vals=first.(radial)
            println(io,join((tag,μ,length(dirs),mean(>(0),vals),mean(x->x[1]>0&&x[2]>0,radial),
                             minimum(vals),median(vals)),','))
        end
    end
end

function main()
    spacing=V.combined_beat_spacing(DISPLACED,ANGLED)
    @assert INITIAL_HELICITIES==(1,-1,-1)
    angles=map(m->shifted(ANGLED,m),MASKS)
    displacements=map(m->merge(DISPLACED,(;helicities=map(f->f ? -1 : 1,m))),MASKS)
    as=map(a->diagnose(nothing,a),angles)
    ds=map(d->diagnose(d,nothing),displacements)
    cs=Matrix{NamedTuple}(undef,8,8)
    Threads.@threads for j in 1:8
        for i in 1:8
            cs[i,j]=diagnose(displacements[i],angles[j])
        end
    end
    open(joinpath(@__DIR__,"scan.csv"),"w") do io
        names=("root","restoring_and_stable","growth_per_s","min_stiffness_N_per_m","min_damping_kg_per_s","bare_Hz","residual_N")
        println(io,join(("displaced_flip_mask","angled_pi_mask",
            (tag*"_"*name for tag in TYPES for name in names)...),','))
        for j in 1:8,i in 1:8
            println(io,join((i-1,j-1,row(as[j])...,row(ds[i])...,row(cs[i,j])...),','))
        end
    end
    good=[(i,j) for j in 1:8 for i in 1:8 if as[j].stable && ds[i].stable && cs[i,j].stable]
    isempty(good) && error("No common configuration meets the stability criteria")
    println("Stable in all three: ", [(i-1,j-1) for (i,j) in good])
    # Prefer the stable configuration with the fewest phase changes, then
    # keep the combination with the strongest weakest common stiffness.
    sort!(good;by=((i,j),)->(count(identity,MASKS[j]),-min(minimum(as[j].stiffness),
                                                         minimum(ds[i].stiffness),minimum(cs[i,j].stiffness))))
    i,j=first(good)
    selected=(as[j],ds[i],cs[i,j])
    details=Dict{String,Any}(t=>detailed_dict(d) for (t,d) in zip(TYPES,selected))
    details["settings"]=Dict("cooling_helicities"=>collect(INITIAL_HELICITIES),
        "displaced_flip_mask"=>i-1,"angled_pi_mask"=>j-1,"minimum_cross_family_beat_Hz"=>spacing,
        "displaced_power_W"=>DISPLACED.power,"angled_power_W"=>ANGLED.power,
        "displaced_waist_m"=>DISPLACED.waist,"angled_waist_m"=>ANGLED.waist,
        "displaced_separation_m"=>DISPLACED.separation,"wavelength_m"=>ANGLED.wavelength)
    open(io->TOML.print(io,details;sorted=true),joinpath(@__DIR__,"diagnostics.toml"),"w")
    for (tag,d) in zip(TYPES,selected)
        J,D=matrices(d.f,d.r;dx=DX/2,dv=DV/2)
        println(tag," ",row(d)," convergence ",(norm(J-d.J)/norm(d.J),norm(D-d.D)/norm(d.D)))
    end
    write_details(selected)
end

abspath(PROGRAM_FILE)==(@__FILE__) && main()
