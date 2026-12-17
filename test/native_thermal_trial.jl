# Re-run one proposed step with only the held-field gas convergence change.
# The stock radiation coordinates, transfer and controller are unchanged.
include("../scripts/refine_cloud_step.jl")
include("../scripts/verified_cloud.jl")
using LinearAlgebra: BLAS
using Titan.Residuals: compute_scales

function trial(lit,run,pin,out,k)
    @assert Threads.nthreads()==BLAS.get_num_threads()==1
    verify_cloud_inputs(run,pin,k-1,k)
    _,cfg,bc = Experiment.restore(run;exact_runtime=true)
    before = archived_cloud_state(run,cfg,k-1)
    expected = archived_cloud_state(run,cfg,k)
    @assert before.dt_next == expected.dt
    st,stage = copy(before),copy(before)
    L = Experiment.check_layout(st,cfg)
    lines = H2Coupling(replay_tables(lit,run),st.nz)
    nk = NKWorkspace(L.neqn,st.nz+1;max_gmres=cfg.solver.gmres_max_iter)
    mkdir(out)
    res = advance_step!(st,nk,cfg,bc,L;lines,st_g_out=stage)
    @assert res.ok && res.mode == :trbdf2 && _clock(st)==_clock(expected)
    @assert res.dt_used==expected.dt && st.r==before.r && st.step==k
    ledger = refinement_energy(before,stage,st,cfg,bc,res)
    budget = Experiment.radiation_budget(st,L,lines,res)
    old_n = build_old_stage(before,cfg)
    old_s = combine_bdf2_old(before,stage,cfg;bc,old_n)
    dt = res.dt_used
    for (part,state,old,theta,h,rows,line) in
        ((:tr,stage,old_n,0.5,GAMMA,lines.midpoint_rows,res.h2.midpoint),
         (:bdf,st,old_s,1.,C2,lines.endpoint_rows,res.h2.endpoint))
        seconds=h*dt
        @assert !any(compute_scales(state,cfg;dt=seconds).rad_therm)
        data=_line_snapshot(state,old,cfg,bc,L,seconds,theta,nothing)
        for zone in 1:st.nz
            energy=data[:dm][zone]*data[:cs][zone]^2
            gas=rows[(zone-1)*L.neqn+L.it]
            @assert abs(gas)*seconds <= cfg.solver.newton_tol*energy
            Experiment.append_row(joinpath(out,"check.csv"),
                (;part,zone,seconds,energy,gas))
        end
        Experiment.append_row(joinpath(out,"lines.csv"),
            (;part,line.solves,line.newton,line.gmres,line.thermal,line.relative,line.held,line.escaped))
    end
    save_checkpoint(joinpath(out,"end.h5"),st,cfg)
    record=(;step=k,dt,st.time,st.time_lo,res.niters,gmres=nk.gmres_total,lines.transfers,
            res.err_est,ledger.dE_tot,ledger.src_net,ledger.flux_work,ledger.imbalance,
            res.h2.escaped_erg,res.h2.held_erg,budget.signed_erg)
    Experiment.append_row(joinpath(out,"summary.csv"),record)
    println(record)
    verify_cloud_inputs(run,pin,k-1,k)
end

trial(ARGS[1:4]...,parse(Int,ARGS[5]))
