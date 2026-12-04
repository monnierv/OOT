include("OOT2DVisualizer.jl")

# Use the same GLMakie window and event loop as the 2D viewer.
if abspath(PROGRAM_FILE) == @__FILE__
    import GLMakie
    GLMakie.activate!()
    study = OOT2DVisualizer.plot_dressed_comparison()
    screen = display(GLMakie.Screen(;title="OOT transverse dressed-state comparison"),study.fig)
    wait(screen)
end
