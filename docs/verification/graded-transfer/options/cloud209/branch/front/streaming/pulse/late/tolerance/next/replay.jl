include("../../../replay.jl")

# Stop inside archived step 5118. The reference reuses the prefix through 5117.
mode = ARGS[4]
run_pulse(ARGS[1:3]...,mode;first_step=5091,last_step=5118,
          target=136594552449000.,rtol_factor=mode=="trial" ? 4. : 1.)
