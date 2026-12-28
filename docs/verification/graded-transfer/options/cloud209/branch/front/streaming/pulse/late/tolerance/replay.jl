include("../../replay.jl")

# Same controller history and first proposal. Only the curvature tolerance changes.
run_pulse(ARGS[1:3]...,"trial";first_step=4915,last_step=4931,
          target=136594543667000.,rtol_factor=parse(Float64,ARGS[4]))
