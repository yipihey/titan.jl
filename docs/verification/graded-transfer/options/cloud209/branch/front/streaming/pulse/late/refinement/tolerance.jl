# Rerun selected dyadic schedules independently of adaptive step proposals.
include(abspath("scripts/graded_tolerance.jl"))

function audit(lit,root,refined,out)
    tables = replay_tables(lit,root)
    _,cfg,bc = Experiment.restore(root;exact_runtime=true)
    paths = [joinpath(root,"ck",@sprintf("ck_%09d.h5",i)) for i in (4915,4916)]
    (start,a),(stop,b) = load_checkpoint.(paths)
    @assert cfg==a==b && (start.step,stop.step)==(4915,4916)
    mkdir(out)
    nt,ht = cfg.solver.newton_tol,cfg.solver.h2_coupling_tol
    for (n,label,newton,line) in ((4,"control",nt,ht),(4,"newton",nt/10,ht),
                                   (4,"line",nt,ht/10),(1,"newton",nt/10,ht),
                                   (2,"newton",nt/10,ht),(8,"newton",nt/10,ht))
        trial = trial_config(cfg,newton,line)
        ref,c = load_checkpoint(joinpath(refined,"bins-$n.h5"))
        @assert c==cfg && refinement_clock(ref)==refinement_clock(stop)
        st,stage = copy(start),copy(start)
        L = Experiment.check_layout(st,trial)
        nk = NKWorkspace(L.neqn,st.nz+1;max_gmres=trial.solver.gmres_max_iter)
        lines = H2Coupling(tables,st.nz)
        check_h2_mode(st,trial,lines)
        for i in 1:n
            goal = Titan.State.clock_after(refinement_clock(start)...,stop.dt*(i/n))
            cap = refinement_cap(refinement_clock(st),goal,st.dt_next,trial.solver.dt_min)
            before = copy(st)
            r = advance_step!(st,nk,trial,bc,L;lines,dt_cap=cap,st_g_out=stage)
            ok = r.ok && r.mode===:trbdf2 && refinement_clock(st)==goal && r.dt_used==cap
            info = (;label,n,i,newton,line,cap,ok,r.dt_used,r.niters,r.err_est)
            if !ok
                Experiment.append_row(joinpath(out,"failed.csv"),info)
                label=="control" && error("Control failed")
                break
            end
            ledger = check_trbdf2_energy(before,stage,st,trial,bc,r.dt_used;h2=r.h2)
            row = (;info...,st.time,st.time_lo,T=st.T[120],x=st.x_chem[I_H2,120],
                   ledger.imbalance,lines.transfers,gmres=nk.gmres_total)
            Experiment.append_row(joinpath(out,"steps.csv"),row)
            i==n || continue
            label=="control" && !isequal(st,ref) && error("Control differs")
            Experiment.append_row(joinpath(out,"endpoints.csv"),
                (;row...,delta_T=row.T-ref.T[120],delta_x=row.x-ref.x_chem[I_H2,120]))
        end
    end
end
audit(ARGS...)
