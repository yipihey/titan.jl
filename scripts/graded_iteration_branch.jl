# Compare an explicit iteration branch with free adaptive evolution from
# the pinned parent. Keep independent clocks and report their separation.
include("graded_line_options.jl")

function iteration_branch(lit,root,out)
    start,base,bc = Experiment.restore(joinpath(root,"parent");exact_runtime=true)
    # Offline replay in the parent's exact runtime. The child may have
    # compiled from source when no package image existed at its new path.
    stop,trial,_ = Experiment.restore(root)
    runtime = Experiment.TOML.parsefile(joinpath(root,"latest.toml"))["runtime"]
    for (key,value) in Experiment.runtime_signature()
        key=="titan_load_mode" || runtime[key]==value || error("Changed runtime: $key")
    end
    println((;recorded=runtime["titan_load_mode"],replay=Experiment.titan_load_mode()))
    base.solver.h2_iteration===:secant && !base.solver.h2_local_start || error("Expected secant parent")
    line_config(base,true,true)==trial || error("Unexpected configuration changes")
    Experiment.digest(joinpath(root,"boundary.toml"))==
        Experiment.digest(joinpath(root,"parent","boundary.toml")) || error("Changed boundary")
    checkpoint(i) = joinpath(root,"ck",@sprintf("ck_%09d.h5",i))
    first,c = load_checkpoint(checkpoint(start.step))
    c==trial && isequal(start,first) && stop.step>=start.step+3 || error("Invalid branch point")
    tables = replay_tables(lit,root)
    L = Experiment.check_layout(start,base)
    mkdir(out)
    function evolve(cfg,label)
        st = copy(start)
        stage = copy(st)
        nk = NKWorkspace(L.neqn,st.nz+1;max_gmres=cfg.solver.gmres_max_iter)
        lines = H2Coupling(tables,st.nz)
        check_h2_mode(st,cfg,lines)
        for step in start.step+1:stop.step
            before = copy(st)
            gm,nt,nr = nk.gmres_total,lines.transfers,lines.reuses
            tm = @timed advance_step!(st,nk,cfg,bc,L;lines,st_g_out=stage)
            r = tm.value
            r.ok && r.mode===:trbdf2 && st.step==step || error("Invalid step")
            ledger = check_trbdf2_energy(before,stage,st,cfg,bc,r.dt_used;h2=r.h2)
            saved,c = load_checkpoint(checkpoint(step))
            c==trial && st.r==saved.r || error("Grid or configuration changed")
            exact = isequal(st,saved)
            if label=="trial"
                for key in fieldnames(SimState)
                    a,b = getfield(st,key),getfield(saved,key)
                    isequal(a,b) && continue
                    change = a isa AbstractArray ? maximum(abs,a.-b) : a isa Number ? abs(a-b) : NaN
                    Experiment.append_row(joinpath(out,"differences.csv"),(;step,key,change))
                end
                save_checkpoint(joinpath(out,"trial-$step.h5"),st,cfg)
            end
            closure = maximum(max(b.relative,b.thermal) for b in (lines.midpoint,lines.endpoint))
            closure<=cfg.solver.h2_coupling_tol || error("Failed H2 closure")
            row = (;label,step,exact,sha=Experiment.digest(checkpoint(step)),st.time,st.time_lo,
                delta_s=(st.time-saved.time)+(st.time_lo-saved.time_lo),r.dt_used,r.err_est,r.niters,
                gmres=nk.gmres_total-gm,transfers=lines.transfers-nt,reuses=lines.reuses-nr,
                closure,ledger.imbalance,r.h2.escaped_erg,
                max_K=maximum(abs,st.T.-saved.T),max_x=maximum(abs,st.x_chem.-saved.x_chem),
                max_rho=maximum(abs,(st.rho.-saved.rho)./saved.rho),
                wall=tm.time,compile=tm.compile_time,bytes=tm.bytes)
            Experiment.append_row(joinpath(out,"steps.csv"),row)
            println(row)
            flush(stdout)
            if label=="trial" && runtime["titan_load_mode"]==Experiment.titan_load_mode()
                exact || error("Same-runtime mismatch at $step")
            end
        end
        st
    end
    evolve(base,"control")
    endpoint = evolve(trial,"trial")
    before,c = load_checkpoint(joinpath(out,"trial-$(stop.step-1).h5"))
    c==trial || error("Wrong restart settings")
    line_trial(tables,before,endpoint,trial,bc,out,"control")===nothing && error("Restart failed")
    recorded,_ = load_checkpoint(checkpoint(stop.step-1))
    cross = line_trial(tables,recorded,stop,trial,bc,out,"cross")
    println((;cross_exact=cross!==nothing && isequal(cross.st,stop)))
end
abspath(PROGRAM_FILE)==(@__FILE__) && iteration_branch(ARGS...)
