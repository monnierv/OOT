include("study.jl")

data=TOML.parsefile(joinpath(@__DIR__,"diagnostics.toml"))
cases=("original","retuned_original","improved","tilted_candidate")
function from_record(record)
    axes = map(record["bisectors"],record["displacements"]) do k,u
        (;k,u,v=cross(k,u))
    end
    m = merge(BASE,(;axes,helicities=Tuple(record["aux_helicities"])))
    c = cooling(record["bare_detuning_Hz"],Tuple(record["cooling_helicities"]))
    return m,c,1e-6.*record["equilibrium_um"]
end

open(joinpath(@__DIR__,"profiles.csv"),"w") do io
    println(io,"geometry,axis,displacement_um,Bx_uT,By_uT,Bz_uT,principal_B_uT,gradient_T_m,pair1_Bx_uT,pair1_By_uT,pair1_Bz_uT,pair2_Bx_uT,pair2_By_uT,pair2_Bz_uT,pair3_Bx_uT,pair3_By_uT,pair3_Bz_uT")
    for tag in ("original","improved","tilted_candidate")
        m,_,_=from_record(data[tag])
        factor=svd(V.analytic_gradient(m,2))
        dirs=vcat(collect(AX),[Tuple(factor.V[:,i]) for i in 1:3])
        orientation=vcat(collect(AX),[Tuple(factor.U[:,i]) for i in 1:3])
        for (i,axis) in enumerate(dirs), s in -400.:1.:400.
            r=(s*1e-6).*axis
            p=V.sample(m,r,:displaced,2;shifts=false)
            contributions=[V.sample(m,r,:displaced,2;shifts=false,pair_ids=j:j).B for j in 1:3]
            @assert isapprox(sum(contributions),p.B;atol=1e-20)
            name=i<=3 ? V.AXIS_NAMES[i] : "SVD"*string(i-3)
            println(io,join((tag,name,s,(1e6 .* p.B)...,1e6dot(p.B,orientation[i]),
                dot(orientation[i],p.G*collect(axis)),(1e6 .* reduce(vcat,contributions))...),','))
        end
    end
end

open(joinpath(@__DIR__,"force_maps.csv"),"w") do io
    println(io,"geometry,plane,u_um,v_um,Fu_N,Fv_N,normal_N")
    xy=range(-200.,200.;length=81)
    for tag in cases
        m,c,_=from_record(data[tag])
        for (u,v,w) in ((1,2,3),(1,3,2),(2,3,1))
            plane=V.AXIS_NAMES[u]*V.AXIS_NAMES[v]
            fs=Matrix{Vector{Float64}}(undef,length(xy),length(xy))
            Threads.@threads for j in eachindex(xy)
                for i in eachindex(xy)
                    r=1e-6.*(xy[i].*AX[u].+xy[j].*AX[v])
                    fs[i,j]=force(m,c,r)
                end
            end
            for j in eachindex(xy),i in eachindex(xy)
                f=fs[i,j]
                println(io,join((tag,plane,xy[i],xy[j],f[u],f[v],f[w]),','))
            end
        end
    end
end

function golden_sphere(n)
    map(1:n) do i
        z=1-2*(i-.5)/n
        φ=π*(3-sqrt(5))*i
        t=sqrt(1-z^2)
        [t*cos(φ),t*sin(φ),z]
    end
end

open(joinpath(@__DIR__,"shells.csv"),"w") do io
    println(io,"geometry,radius_um,directions,inward_fraction,inward_and_damped_fraction,worst_z_inward_N")
    dirs=vcat(golden_sphere(96),[collect(s.*a) for a in AX for s in (-1,1)])
    for tag in cases
        m,c,r=from_record(data[tag])
        for μ in (10,25,50,75,100,125,150,175,200,250)
            radial=map(dirs) do n
                x=r+(1e-6*μ).*n
                f=dot(force(m,c,x),n)
                β=-dot(force(m,c,x,DV.*n)-force(m,c,x,-DV.*n),n)/(2DV)
                (;f,β)
            end
            println(io,join((tag,μ,length(dirs),mean(x->x.f<0,radial),
                mean(x->x.f<0&&x.β>0,radial),minimum(-x.f for x in radial[end-1:end])),','))
        end
    end
end

for tag in cases
    m,c,r=from_record(data[tag])
    G=V.analytic_gradient(m,2)
    df=hcat([(V.sample(m,DX.*a,:displaced,2;shifts=false).B-
              V.sample(m,-DX.*a,:displaced,2;shifts=false).B)/(2DX) for a in AX]...)
    @assert norm(df-G)/norm(G)<1e-6
    grad2=hcat([(force(m,c,r.+DX/2 .*a)-force(m,c,r.-DX/2 .*a))/DX for a in AX]...)
    damp2=-hcat([(force(m,c,r,DV/2 .*a)-force(m,c,r,-DV/2 .*a))/DV for a in AX]...)
    d=data[tag]
    K=transpose(hcat(d["stiffness_N_per_m"]...))
    D=transpose(hcat(d["damping_kg_per_s"]...))
    println(tag," relative errors (field gradient, stiffness, damping): ",
            (norm(df-G)/norm(G),norm(grad2+K)/norm(K),norm(damp2-D)/norm(D)))
end
