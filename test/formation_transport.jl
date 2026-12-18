# Boundary inputs for the dual mass and momentum budgets around the
# first sonic transition. Evaluate the original endpoint operator.
include("../scripts/cloud_velocity.jl")
include("../scripts/replay_tables.jl")

function transport(tables,root,out,start,stop,n)
    pin = joinpath(root,"pin","prefix.sha256")
    replay_tables(tables,root)
    trial_replay(root,pin,out,start:stop,n;ir_snapshot=true) do st,cfg,bc,L,sink
        w = _resid_ws(Float64,st.nz,L.ng,L.ns,st.nnuc)
        cfg.mesh.geometry===:spherical && cfg.mesh.regular_centre && st.r[1]==0 &&
            w.rθ==st.r && w.dθ==st.rho && w.uθ==st.u && !cfg.hydro.hydrostatic ||
            error("Expected a regular fixed sphere at zero increment")
        for k in 1:n
            w.dm_z[k]==(w.dmdt[k]+w.dmdt[k+1])/2 || error("Unexpected dual mass flux")
            row = (;step=st.step,shell=k,gas=w.pθ[k],turbulent=w.Ptθ[k],
                   stress=w.qf_av[k],heat=-w.av_heat[k],flux=w.dm_z[k],velocity=w.u_z[k])
            all(isfinite,values(row)) || error("Nonfinite transport")
            Experiment.append_row(joinpath(out,"transport.csv"),row)
        end
    end
    verify_cloud_inputs(root,pin,start:stop)
end

length(ARGS)==6 || error("Expected TABLES SLICE FRESH_DIR FIRST LAST COUNT")
transport(ARGS[1:3]...,parse.(Int,ARGS[4:6])...)
