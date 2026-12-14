# Replay the pinned coupled window, saving the thermal and radiation rows
# with their held H₂ field. The TR stage file is scratch, never a restart.
include("refine_cloud_step.jl")
include("verified_cloud.jl")

function energy_window(lit,root,pin,reference,out,control=nothing)
    verify_cloud_inputs(root,pin,[259,263])
    _,cfg,bc = Experiment.restore(root;exact_runtime=true)
    initial = archived_cloud_state(root,cfg,259)
    goal = _clock(archived_cloud_state(root,cfg,263))
    L = Experiment.check_layout(initial,cfg)
    tables = replay_tables(lit,cfg)
    fresh() = (NKWorkspace(L.neqn,initial.nz+1;max_gmres=cfg.solver.gmres_max_iter),
               H2Coupling(tables,initial.nz))
    mkdir(out)
    function advance(s,nk,lines,bins,target)
        before,stage = copy(s),copy(s)
        cap = refinement_cap(_clock(s),target,s.dt_next,cfg.solver.dt_min,true)
        timing = @timed advance_step!(s,nk,cfg,bc,L;lines,dt_cap=cap,st_g_out=stage)
        res = timing.value
        res.ok && res.mode == :trbdf2 && _clock(before)<_clock(s)<=target || error("Failed step $res")
        local b = refinement_energy(before,stage,s,cfg,bc,res)
        rad = Experiment.radiation_budget(s,L,lines,res)
        row = (;bins,rad...,time_s=s.time,time_lo_s=s.time_lo,b.dE_tot,b.flux_work,b.src_net,
                b.imbalance,res.h2.escaped_erg,res.h2.held_erg,centre_K=s.T[1],centre_rho=s.rho[1],
                centre_xH2=s.x_chem[I_H2,1])
        Experiment.append_row(joinpath(out,"budgets.csv"),row)
        Experiment.append_row(joinpath(out,"stage-energy.csv"),
            (;bins,step=s.step,res.dt_used,res.h2.held_erg,tr_held_erg_s=res.h2.midpoint.held,
              bdf_held_erg_s=res.h2.endpoint.held,res.h2.escaped_erg,b.imbalance,b.flux_work,b.src_net,b.dE_tot))
        stem = joinpath(out,"b$bins-$(s.step)")
        save_checkpoint(stem*"-tr-only.h5",stage,cfg)
        save_checkpoint(stem*"-end.h5",s,cfg)
        for (label,rows) in (("tr",lines.midpoint_rows),("bdf",lines.endpoint_rows))
            open(stem*"-$label.f64","w") do io
                write(io,rows)
            end
        end
        println((;bins,step=s.step,s.dt,b.imbalance,rad.absolute_erg,wall=timing.time))
        flush(stdout)
    end
    if isnothing(control)
        s = copy(initial)
        nk,lines = fresh()
        while _clock(s)<goal
            advance(s,nk,lines,1,goal)
        end
        s.step==266 && _clock(s)==goal || error("Different window")
    end
    # Require every unscaled radiation ledger, signed energy term and clock
    # to agree with the previously published uninterrupted path.
    expected = [replace(line,r"^window,"=>"1,") for line in readlines(reference) if startswith(line,"window,")]
    source = isnothing(control) ? out : control
    actual = filter(x->startswith(x,"1,"),readlines(joinpath(source,"budgets.csv")))
    actual==expected || error("Different window")
    a,c = load_checkpoint(joinpath(source,"b1-264-end.h5"))
    endpoint,d = load_checkpoint(joinpath(source,"b1-265-end.h5"))
    c==d==cfg && (a.step,endpoint.step)==(264,265) &&
        Titan.State.clock_after(_clock(a)...,endpoint.dt)==_clock(endpoint) || error("Wrong input interval")
    # The unmodified path already supplies its one-step measurement.
    # A solver comparison starts every resolution at that same checkpoint.
    for bins in (isnothing(control) ? (2,4) : (1,2,4))
        state = copy(a)
        work,field = fresh()
        target = _clock(a)
        for i in 1:bins
            target = Titan.State.clock_after(target...,endpoint.dt/bins)
            while _clock(state)<target
                advance(state,work,field,bins,target)
            end
        end
        _clock(state)==_clock(endpoint) || error("Missed comparison time")
    end
    verify_cloud_inputs(root,pin,[259,263])
    println("All requested intervals reached exact targets")
end

abspath(PROGRAM_FILE)==(@__FILE__) && energy_window(ARGS...)
