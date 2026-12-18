# Recover instantaneous face forces at fixed radii in a fresh process.
include("../scripts/cloud_velocity.jl")
include("../scripts/replay_tables.jl")

function forces(lit,root,out,paths)
    stop,cfg,bc = verified_replay_context(root,joinpath(root,"pin","prefix.sha256"),439:440)
    L = Experiment.check_layout(stop,cfg)
    replay_tables(lit,cfg)
    mkdir(out)
    for path in paths
        st,c = load_checkpoint(path)
        @assert c==cfg && st.r==stop.r && (st.time,st.time_lo)==(stop.time,stop.time_lo)
        old = Titan.Residuals.build_old_stage(st,cfg;ir_snapshot=true)
        sink = Titan.Trbdf2._line_snapshot(st,old,cfg,bc,L,st.dt_next,1.,nothing)
        name = basename(dirname(dirname(path)))*"-"*basename(dirname(path))
        dest = joinpath(out,name*".csv")
        @assert !ispath(dest)
        for k in 1:st.nz-1
            f = face_velocity_rate(st,cfg,L,sink,k)
            a = sink[:momentum]
            Experiment.append_row(dest,(;f...,time_lo_s=st.time_lo,p_gas=old.p_gas[k],
                p_turb=old.P_turb[k],radiation=a.radiation[k],viscosity=a.viscosity[k],
                advection=a.advection[k]))
        end
    end
end

length(ARGS)>3 || error("Expected TABLES SLICE NEW_DIR CHECKPOINTS...")
forces(ARGS[1:3]...,ARGS[4:end])
