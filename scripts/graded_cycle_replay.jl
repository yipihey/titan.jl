# Offline sensitivity test. Never write a restart or change the running solver.
include("refine_cloud_step.jl")
using Titan.PrimordialNet: I_HD,I_DP,I_HP

function replay_cycle(label,lit,root,out,steps...)
    tables = replay_tables(lit,root)
    latest,cfg,bc = Experiment.restore(root;exact_runtime=true)
    cfg.microphysics.include_deuterium || error("Need HD kinetics")
    mkdir(out)
    for arg in steps
        step = parse(Int,arg)
        0<step<=latest.step || error("Unpublished step")
        paths = [joinpath(root,"ck",@sprintf("ck_%09d.h5",i)) for i in (step-1,step)]
        hashes = Experiment.digest.(paths)
        (initial,a),(reference,b) = load_checkpoint.(paths)
        a==cfg==b && initial.step==step-1 && reference.step==step &&
            initial.dt_next==reference.dt && initial.r==reference.r || error("Need a free step")
        L = Experiment.check_layout(initial,cfg)
        nk = NKWorkspace(L.neqn,initial.nz+1;max_gmres=cfg.solver.gmres_max_iter)
        lines = H2Coupling(tables,initial.nz)
        check_h2_mode(initial,cfg,lines)
        st,stage = copy(initial),copy(initial)
        println("Starting $label step $step")
        flush(stdout)
        tm = @timed advance_step!(st,nk,cfg,bc,L;lines,st_g_out=stage)
        res = tm.value
        hashes==Experiment.digest.(paths) || error("Original checkpoint changed")
        matched = res.ok && res.mode==:trbdf2 && st.step==step && st.r==reference.r &&
                  refinement_clock(st)==refinement_clock(reference) && res.dt_used==reference.dt
        label=="control" && !(matched && isequal(st,reference)) && error("Control did not reproduce")
        work = (;label,step,start_sha=hashes[1],end_sha=hashes[2],dt=reference.dt,res.ok,matched,
                res.dt_used,res.niters,gmres=nk.gmres_total,lines.transfers,
                rejected_newton=st.ctrl.n_reject_newton-initial.ctrl.n_reject_newton,
                rejected_error=st.ctrl.n_reject_err-initial.ctrl.n_reject_err,
                wall_s=tm.time,compile_s=tm.compile_time,bytes=tm.bytes)
        Experiment.append_row(joinpath(out,"work.csv"),work)
        println(work)
        flush(stdout)
        matched || continue
        ledger = check_trbdf2_energy(initial,stage,st,cfg,bc,res.dt_used;h2=res.h2)
        Experiment.append_row(joinpath(out,"ledger.csv"),(;label,step,ledger.imbalance,
            res.h2.escaped_erg,res.h2.held_erg,res.err_est))
        for k in 1:st.nz
            row = (;label,step,k,T=st.T[k],rho=st.rho[k],u=st.u[k+1],H2=st.x_chem[I_H2,k],
                   HD=st.x_chem[I_HD,k],Dp=st.x_chem[I_DP,k],Hp=st.x_chem[I_HP,k])
            Experiment.append_row(joinpath(out,"zones.csv"),row)
        end
    end
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    ARGS[1] in ("control","reverse") || error("Expected control or reverse")
    if ARGS[1]=="reverse"
        # Replace only the reverse neutral exchange coefficient in this Julia
        # process. Match the archived K₂/K_HD for unmodified atomic densities.
        # Do not change the charged pair or the stored starting abundances.
        @eval Titan.PrimordialNet begin
            @inline function _hd_exchange(T, nD, nDp, nHD, nH, nHp, nH2)
                R_fr = hd_k52(T)*nDp*nH2 - hd_k53(T)*nHD*nHp
                forward = hd_k54(T)
                reverse = forward*exp((D0_H2_ERG-D0_HD_ERG)/(K_BOLTZ*T))
                R_fr, forward*nD*nH2 - reverse*nHD*nH
            end
        end
    end
    Base.invokelatest(replay_cycle,ARGS...)
end
