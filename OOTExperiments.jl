include(joinpath(@__DIR__, "OOT.jl"))

using .OOT
using Random
using Printf
using Test

# Edit these settings or add another entry to compare configurations.
function oot_configurations()
    common = (atom_count=20, total_steps=100_000, record_interval=25)
    return (
        baseline=initialize_oot(; common...),
        wider_angle=initialize_oot(; common..., crossing_half_angle=0.01), # rad
    )
end

function test_oot_result(result)
    @testset "Simulation output" begin
        @test length(result.positions) == result.config.atom_count
        @test result.duration == result.config.total_steps * result.config.time_step
        @test result.retained_fraction ≈ count(!, result.escaped) / result.config.atom_count

        for j in eachindex(result.positions)
            times = result.times[j]
            @test first(times) == 0.0
            @test all(>(0), diff(times))
            @test length(times) == length(result.trajectories[j]) ==
                  length(result.momentum_history[j]) == length(result.state_history[j])
            @test last(result.trajectories[j]) == result.positions[j]
            if !result.escaped[j]
                @test last(times) ≈ result.duration
            end
        end
    end
end

function run_oot_experiments(; seed=42, show_plots=false)
    # Start every configuration with the same random seed for comparison.
    return map(pairs(oot_configurations()) |> collect) do (name, config)
        wall_time = @elapsed result = simulate(config; rng=Xoshiro(seed))
        @printf "%s simulated time: %.9f s (%d steps × %.9g s), wall time: %.6f s\n" name result.duration config.total_steps config.time_step wall_time
        @testset "$name" begin
            test_oot_result(result)
        end
        println(name, " retained ", round(100 * result.retained_fraction; digits=1), "%")
        if show_plots
            foreach(display, values(plot_results(result)))
        end
        return name => result
    end
end

function open_oot_plot_windows(results)
    GLMakie.activate!()
    return [
        display(GLMakie.Screen(; title="$name — $plot_name"), figure)
        for (name, result) in results
        for (plot_name, figure) in pairs(plot_results(result))
    ]
end

if abspath(PROGRAM_FILE) == (@__FILE__)
    results = run_oot_experiments()
    if "--plot" in ARGS
        import GLMakie
        screens = open_oot_plot_windows(results)
        foreach(wait, screens)
    end
end
