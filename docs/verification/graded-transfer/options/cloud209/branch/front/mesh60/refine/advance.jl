include("audit.jl")

function trial(lit,root,folder,steps)
    (;cfg,bc) = Experiment.restore(root)
    tables = replay_tables(lit,cfg)
    for step in steps
        before,c = load_checkpoint(joinpath(folder,"split-$step.h5"))
        @assert before.step==step && cfg==c
        st,stage = copy(before),copy(before)
        L = Experiment.check_layout(st,cfg)
        nk = NKWorkspace(L.neqn,st.nz+1;max_gmres=cfg.solver.gmres_max_iter)
        lines = H2Coupling(tables,st.nz)
        check_h2_mode(st,cfg,lines)
        result = advance_step!(st,nk,cfg,bc,L;lines,st_g_out=stage)
        println(step," ",result.ok," ",result.mode," ",result.dt_used)
        flush(stdout)
        result.ok && result.mode===:trbdf2 || error("Failed to restart after split")
        budget = check_trbdf2_energy(before,stage,st,cfg,bc,result.dt_used;h2=result.h2)
        peak = Titan.Trbdf2.error_peak(before,stage,st,cfg;dt=result.dt_used)
        row = (;step,proposal=before.dt_next,result.dt_used,result.niters,lines.transfers,
               peak.family,peak.k,peak.value,T=st.T[1],rho=st.rho[1],xH2=st.x_chem[I_H2,1],
               du=maximum(abs.(st.u-before.u)),imbalance=budget.imbalance)
        Experiment.append_row(joinpath(folder,"advance.csv"),row)
        save_checkpoint(joinpath(folder,"next-$step.h5"),st,cfg)
    end
end

trial(ARGS[1:3]...,parse.(Int,ARGS[4:end]))
