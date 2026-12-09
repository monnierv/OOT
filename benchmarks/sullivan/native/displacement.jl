include("run.jl")

function stationary(z,beams,quads,gradient,phase;auxiliary=true)
    model=local_model((0.,0.,z),beams,quads,gradient,phase)
    A=map(c->reshape(collect(absorption(c,Z)),3,1),model.cooling)
    J=(map(adjoint,A)...,Shared.SPONTANEOUS...)
    G=Engine.lindblad_generator((zeros(ComplexF64,1,1),model.H),(A,J))
    id=Matrix{ComplexF64}(I,3,3)
    aux=auxiliary ? model.channels : ()
    for L in aux
        row=reshape(collect(L),1,3)
        K=row'*row
        G[2:10,2:10].+=vec(id/3)*transpose(vec(transpose(K)))-
                          (kron(id,K)+kron(transpose(K),id))/2
    end
    trrow=[1.,vec(id)...]
    G[1,:].=trrow.*Shared.Γ
    rhs=zeros(ComplexF64,10)
    rhs[1]=Shared.Γ
    state=G\rhs
    ρ=reshape(state[2:10],3,3)
    pg=real(state[1])
    cooling=sum(model.directions[i][3]*(pg*sum(abs2,a)-real(only(a'*ρ*a)))
                for (i,a) in enumerate(A))*Field.HBAR*Shared.K
    optical=-Field.HBAR*(pg*model.dg[3]+real(tr(ρ*model.derivatives[3])))
    auxiliary_force=0.
    for (i,L) in enumerate(aux)
        row=reshape(collect(L),1,3)
        m=model.modes[i]
        auxiliary_force+=m.recoil*m.mode.k[3]*real(only(row*ρ*row'))
    end
    return (cooling,optical,auxiliary_force)
end

function displacement()
    beams=Shared.cooling_beams()
    full=Field.optics()
    active=Field.optics(;power=8.)
    gradient=Tuple(diag(Field.analytical_gradient(full)))
    quads=ntuple(q->Tuple(map(prepared_mode,active.modes[4q-3:4q])),4)
    open(joinpath(@__DIR__,"displacement.csv"),"w") do io
        println(io,"z_m,cooling_N,conservative_N,auxiliary_N,total_N")
        for z in range(-.5e-3,.7e-3;length=241)
            f=stationary(z,beams,quads,gradient,0)
            println(io,join((z,f...,sum(f)),','))
        end
    end
    run(1000/Γs;atoms=100,seed=17405,auxiliary=true)
    run(1000/Γs;atoms=100,seed=17405,auxiliary=false)
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    displacement()
end
