# Reconstruct the mass-weighted central H₂ terms on accepted stages.
# Run with the archived native solver project. No changes to the stage solve.
using Titan
include(joinpath(pkgdir(Titan),"scripts","refine_cloud_step.jl"))

function central_window(root,lit,out,first,last)
    1<=first<=last || error("Invalid interval")
    path = joinpath(root,"ck","ck_"*lpad(first-1,9,'0')*".h5")
    st,cfg = Experiment.load_checkpoint(path)
    @assert st.step==first-1 && cfg==Experiment.load_config(joinpath(root,"config.toml"))
    @assert cfg.mesh.mode===:eulerian && cfg.microphysics.include_h2_ali
    bc = Experiment.read_boundary(joinpath(root,"boundary.toml"))
    tables = replay_tables(lit,root)
    lines = H2Coupling(tables,st.nz)
    L = Experiment.check_layout(st,cfg)
    prob = (;st,cfg,bc)
    mkdir(out)
    mkdir(joinpath(out,"ck"))
    Experiment.initialize(out,prob)
    function observe(before,stage,after,dt)
        budget = convection_budget(before,stage,after,cfg,bc,L,dt)
        info = (;step=after.step,time_s=after.time,time_lo_s=after.time_lo,dt_s=dt)
        Experiment.append_row(joinpath(out,"central.csv"),(;info...,budget.transport...))
        for (label,row) in (("midpoint",budget.tr),("endpoint",budget.endpt))
            Experiment.append_row(joinpath(out,"face.csv"),(;info...,stage=label,row...))
        end
    end
    Experiment.run(out,prob,last-first+1,5400.,1,1,3.15576e14;lines,stage_observer=observe)
    @assert st.step==last
end

central_window(ARGS[1:3]...,parse.(Int,ARGS[4:5])...)
