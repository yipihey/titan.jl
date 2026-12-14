# A continuous free-running sensitivity experiment. Never feed a trial into RUN.
# julia --project=SOLVER scripts/cloud_line_sequence.jl TABLES RUN PIN OUT FIRST LAST METHOD TOL
using Titan
using Titan.Trbdf2: H2Coupling, advance_step!
using Titan.EnergyLedger: check_trbdf2_energy
include(joinpath(pkgdir(Titan),"scripts","experiment.jl"))
include("replay_tables.jl")
include("verified_cloud.jl")

function line_sequence(tables,root,pin,out,first,last,method,tol)
    1 <= first < last || error("Expected at least two steps")
    verify_cloud_inputs(root,pin,first-1,last)
    latest,base,bc = Experiment.restore(root;exact_runtime=true)
    latest.step >= last || error("Unpublished interval")
    base.solver.h2_iteration === :picard || error("Expected a Picard reference")
    config = Titan.Config.config_to_dict(base)
    config["solver"]["h2_iteration"] = method
    config["solver"]["h2_coupling_tol"] = tol
    cfg = Titan.Config.config_from_dict(config)
    s = archived_cloud_state(root,base,first-1)
    L = Experiment.check_layout(s,cfg)
    nk = Titan.NewtonKrylov.NKWorkspace(L.neqn,s.nz+1;max_gmres=cfg.solver.gmres_max_iter)
    lines = H2Coupling(replay_tables(tables,root),s.nz)
    stage = copy(s)
    mkdir(out)
    Experiment.toml(joinpath(out,"config.toml"),config)
    for k in first:last
        prev = copy(s)
        gm,tr,re,pr = nk.gmres_total,lines.transfers,lines.reuses,lines.predictions
        # No target or forced dt. A changed controller path ends this comparison.
        timing = @timed advance_step!(s,nk,cfg,bc,L;lines,st_g_out=stage)
        result = timing.value
        result.ok && result.mode == :trbdf2 && s.step == k || error("No TR-BDF2 endpoint at $k")
        save_checkpoint(joinpath(out,"trial-$k.h5"),s,cfg)
        ref = archived_cloud_state(root,base,k)
        (s.time,s.time_lo)==(ref.time,ref.time_lo) || error("Different clocks at $k")
        cfg == base && !isequal(s,ref) && error("Control diverged at $k")
        b = check_trbdf2_energy(prev,stage,s,cfg,bc,result.dt_used;h2=result.h2)
        for (name,x) in ((:midpoint,result.h2.midpoint),(:endpoint,result.h2.endpoint))
            max(x.relative,x.thermal) <= tol || error("Unclosed stage at $k")
            Experiment.append_row(joinpath(out,"closure.csv"),
                (;step=k,stage=name,x.solves,x.held,x.escaped,x.relative,x.thermal))
        end
        row = (;step=k,time_s=s.time,time_lo_s=s.time_lo,dt_s=s.dt,
            newton=result.niters,gmres=nk.gmres_total-gm,transfers=lines.transfers-tr,
            reuses=lines.reuses-re,predictions=lines.predictions-pr,
            rejected_newton=s.ctrl.n_reject_newton-prev.ctrl.n_reject_newton,
            rejected_error=s.ctrl.n_reject_err-prev.ctrl.n_reject_err,
            b.dE_tot,b.flux_work,b.src_net,b.imbalance,result.h2.escaped_erg,result.h2.held_erg,
            centre_K=s.T[1],centre_rho=s.rho[1],centre_xH2=s.x_chem[2,1],
            max_dT=maximum(abs,s.T-ref.T),max_du=maximum(abs,s.u-ref.u),
            max_drho_rel=maximum(abs,(s.rho-ref.rho)./ref.rho),
            max_dx=maximum(abs,s.x_chem-ref.x_chem),max_dp=maximum(abs,s.h2_pops-ref.h2_pops),
            wall_s=timing.time,compile_s=timing.compile_time,bytes=timing.bytes,
            gc_s=timing.gctime,peak_rss_bytes=Sys.maxrss())
        Experiment.append_row(joinpath(out,"sequence.csv"),row)
        println(row)
        flush(stdout)
    end
    verify_cloud_inputs(root,pin,first-1,last)
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    length(ARGS)==8 || error("Expected TABLES RUN PIN OUT FIRST LAST METHOD TOL")
    line_sequence(ARGS[1:4]...,parse(Int,ARGS[5]),parse(Int,ARGS[6]),ARGS[7],parse(Float64,ARGS[8]))
end
