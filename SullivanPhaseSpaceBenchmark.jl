if !isdefined(@__MODULE__, :SullivanFieldBenchmark)
    include("SullivanFieldBenchmark.jl")
end

module SullivanPhaseSpaceBenchmark

using CairoMakie, Printf
import ..SullivanFieldBenchmark as Field

const W = .01
const MASS = 174 * 1.660539e-27
const COOLING_K = 2π * 100 * 25068.222
const COOLING_GAMMA = 2π * 29.13e6
const COOLING_DETUNING = -COOLING_GAMMA/2
const SATURATION = .01
# The Fig. 2 Python rate model uses this numerical waist with SI positions.
const COOLING_WAIST = COOLING_K
const DURATION = .050
const SAMPLES = 400
const LAUNCH_SPEEDS = range(0.,20.;length=11)

function archive_optics()
    λ = 2π*Field.C/Field.OMEGA0
    saturation_intensity = Field.Physics.OpticalPhysics.saturation_intensity(λ,Field.GAMMA/3)
    power = 16*(π*W^2/2)*480*saturation_intensity
    opt = Field.optics(;power,waist=W,displacement=W)
    # The archived field and cooling helicities use the opposite signed
    # optical-spin convention to the SI field benchmark.
    oot(z) = -Field.field(opt,(0.,0.,z))[3]
    h = 1e-5
    slope = (oot(h)-oot(0.))/h
    mot(z) = slope*z
    return (;opt,oot,mot,slope)
end

function acceleration(z,vz,magnetic_field)
    bz = magnetic_field(z)
    zeeman = Field.LANDE*Field.MU_B*bz/Field.HBAR
    mismatch = COOLING_K*vz - zeeman
    # The two axial beams have their on-axis intensity at every z. The
    # four lateral beams provide saturation but zero axial momentum.
    s_total = SATURATION*(2+4exp(-2*(z/COOLING_WAIST)^2))
    forward = inv(1+s_total+4*((COOLING_DETUNING-mismatch)/COOLING_GAMMA)^2)
    backward = inv(1+s_total+4*((COOLING_DETUNING+mismatch)/COOLING_GAMMA)^2)
    return Field.HBAR*COOLING_K*COOLING_GAMMA*SATURATION/(2MASS)*(forward-backward)
end

function path(initial_velocity,magnetic_field)
    dt = DURATION/(SAMPLES-1)
    z = Vector{Float64}(undef,SAMPLES)
    v = similar(z)
    z[1],v[1] = -2W,initial_velocity
    for i in 1:SAMPLES-1
        # Reproduce the archive's position update literally for Fig. 2.
        r1 = z[i]+v[i]*dt
        v[i+1] = v[i]+acceleration(r1,v[i],magnetic_field)*dt
        z[i+1] = r1+v[i+1]*dt
    end
    return (;z,v,captured=abs(last(z))<W/2)
end

function capture_speed(magnetic_field)
    coarse = range(0.,20.;step=.1)
    captured = [path(v,magnetic_field).captured for v in coarse]
    last_capture = findlast(captured)
    @assert !isnothing(last_capture) && last_capture<length(coarse)
    lo,hi = coarse[last_capture],coarse[last_capture+1]
    while hi-lo>1e-5
        mid = (lo+hi)/2
        if path(mid,magnetic_field).captured
            lo = mid
        else
            hi = mid
        end
    end
    return lo
end

function main(output=joinpath(@__DIR__,"figures","sullivan_fig2"))
    mkpath(output)
    models = archive_optics()
    fig = Figure(size=(835,780))
    positions = range(-2.,2.;length=100)
    velocities = range(-24.,24.;length=90)
    colors = cgrad([:blue,:white,:red])
    map_plot = nothing
    open(joinpath(output,"validation.txt"),"w") do io
        @printf(io,"Auxiliary total power %.9f W; matched axial gradient %.9f G/cm\n",
                models.opt.power,100models.slope)
        @printf(io,"Cooling wavelength %.6f nm, Γ/(2π) %.3f MHz, s per beam %.3f\n",
                2π/COOLING_K*1e9,COOLING_GAMMA/(2π*1e6),SATURATION)
        @printf(io,"Launch z/w = −2; time %.1f ms; %d samples; capture |z/w| < 0.5 at final time\n",
                1e3DURATION,SAMPLES)
        for (i,(label,b,reported)) in enumerate((("OOT",models.oot,12.0),("MOT",models.mot,10.1)))
            ax = Axis(fig[i,1];title=label,ylabel="Axial velocity v_z (m/s)",
                xlabel=i==2 ? "Normalized position z/w" : "",
                xticks=-2:2,yticks=-20:10:20)
            if i==1
                hidexdecorations!(ax;grid=false,ticks=false)
            end
            values = [acceleration(W*x,v,b)/1e3 for x in positions,v in velocities]
            map_plot = heatmap!(ax,positions,velocities,values;colormap=colors,colorrange=(-4,4))
            paths = [path(v,b) for v in LAUNCH_SPEEDS]
            for p in paths
                lines!(ax,p.z./W,p.v;color=:black,linestyle=p.captured ? :solid : :dash,
                    linewidth=p.captured ? 1.9 : 1.3)
            end
            limits!(ax,-2,2,-24,24)
            speed = capture_speed(b)
            @printf(io,"%s: capture %.5f m/s vs %.1f reported (difference %+.5f m/s); peak |a_z| %.3f m/s²\n",
                    label,speed,reported,speed-reported,1000maximum(abs,values))
            println(io,"Captured plotted launches (m/s): ",collect(LAUNCH_SPEEDS)[getproperty.(paths,:captured)])
        end
    end
    Colorbar(fig[1:2,2],map_plot;label="Axial acceleration (10³ m/s²)",ticks=-4:4)
    Legend(fig[3,1:2],[LineElement(color=:black),LineElement(color=:black,linestyle=:dash)],
        ["Captured","Uncaptured"];orientation=:horizontal,tellwidth=false,framevisible=false)
    save(joinpath(output,"phase_space.png"),fig;px_per_unit=3)
    print(read(joinpath(output,"validation.txt"),String))
end

end

if abspath(PROGRAM_FILE) == (@__FILE__)
    SullivanPhaseSpaceBenchmark.main(ARGS...)
end
