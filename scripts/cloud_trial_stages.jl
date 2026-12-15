# Recover TR stages from offline trials without modifying their states.
# Replaying the last accepted duration is valid here only if the entire
# endpoint, including the adaptive controller, agrees exactly.
include("cloud_density_cap.jl")

function trial_stages(lit,root,pin,out,requests)
    _,cfg,bc=Experiment.restore(root;exact_runtime=true)
    rates=replay_tables(lit,root)
    mkdir(out)
    for (folder,reference,step) in requests
        verify_cloud_inputs(root,pin,[reference])
        expected=archived_cloud_state(root,cfg,reference)
        before,a=load_checkpoint(joinpath(folder,"trial-$(step-1).h5"))
        after,b=load_checkpoint(joinpath(folder,"trial-$step.h5"))
        a==b==cfg && before.step==step-1 && after.step==step &&
            before.r==after.r==expected.r && _clock(after)==_clock(expected) ||
            error("Different clock, mesh or configuration")
        L=Experiment.check_layout(before,cfg)
        nk=NKWorkspace(L.neqn,before.nz+1;max_gmres=cfg.solver.gmres_max_iter)
        lines=H2Coupling(rates,before.nz)
        mid=copy(before)
        st=copy(before)
        res=advance_step!(st,nk,cfg,bc,L;lines,dt_cap=after.dt,st_g_out=mid)
        res.ok && res.mode==:trbdf2 && isequal(st,after) || error("Restart diverged at $step")
        for stage in (res.h2.midpoint,res.h2.endpoint)
            max(stage.relative,stage.thermal)<=cfg.solver.h2_coupling_tol || error("Open line field")
        end
        dir=joinpath(out,basename(folder),string(step))
        mkpath(dir)
        save_checkpoint(joinpath(dir,"tr-stage-only.h5"),mid,cfg)
        save_checkpoint(joinpath(dir,"bins-1.h5"),st,cfg)
        row=(;trial=basename(folder),reference,step,st.dt,st.time,st.time_lo,
             res.niters,gmres=nk.gmres_total,lines.transfers,res.err_est)
        Experiment.append_row(joinpath(out,"matches.csv"),row)
        println(row)
        flush(stdout)
        verify_cloud_inputs(root,pin,[reference])
    end
end

length(ARGS)>=7 && (length(ARGS)-4)%3==0 || error("Expected TABLES RUN PIN OUT (TRIAL REFERENCE STEP)...")
trial_stages(ARGS[1:4]...,[(ARGS[i],parse(Int,ARGS[i+1]),parse(Int,ARGS[i+2])) for i in 5:3:length(ARGS)])
