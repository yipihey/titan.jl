# Identical collocation equations with the original starting guesses.
# The only dense LW work here measures final stage defects.
include("native_lw_collocation.jl")

function start_collocation(st,old,cfg,bc,L,dt,theta,grid)
    @assert st.r==old.r && cfg.mesh.mode==:eulerian
    solve_id[]+=1
    println((;attempt=solve_id[],dt,theta))
    flush(stdout)
    nothing
end

if abspath(PROGRAM_FILE)==@__FILE__
    install_midpoint(ARGS[1])
    Base.invokelatest(collocation_trial,ARGS...)
end
