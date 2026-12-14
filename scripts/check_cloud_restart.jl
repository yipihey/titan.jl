# Compare retaining the nonlinear and transfer workspaces with a fresh
# restart at a published output time. The original run stays read-only.
# Usage: julia --project=SOLVER scripts/check_cloud_restart.jl TABLES RUN PREFIX STEP NEW_DIR [TRIAL [--secant]]
using Titan
using Titan.NewtonKrylov: NKWorkspace
using Titan.Trbdf2: H2Coupling, advance_step!, check_h2_mode
using Titan.ExplorerFrame: explorer_frame
using Printf: @sprintf
include(joinpath(dirname(Base.active_project()),"scripts","experiment.jl"))
include("replay_tables.jl")
include("verified_cloud.jl")

function check_cloud_restart(tables,root,manifest,step,out;trial=nothing,secant=false)
    latest,cfg,bc = Experiment.restore(root;exact_runtime=true)
    1 <= step < latest.step || error("Need published neighbours on both sides of the restart")
    verify_cloud_inputs(root,manifest,step-1,step+1)
    function read_state(i)
        s,c = load_checkpoint(joinpath(root,"ck",@sprintf("ck_%09d.h5",i)))
        c == cfg && s.step == i && s.r == latest.r || error("Inconsistent fixed-grid checkpoint")
        s
    end
    initial,boundary,expected = read_state.(step-1:step+1)
    if secant
        trial !== nothing && cfg.solver.h2_iteration === :picard ||
            error("Expected a separate secant checkpoint and a Picard reference")
        d = Titan.Config.config_to_dict(cfg)
        d["solver"]["h2_iteration"] = "secant"
        cfg = Titan.Config.config_from_dict(d)
    end
    function read_trial()
        state,settings = load_checkpoint(trial)
        settings==cfg && state.step==step && state.r==latest.r ||
            error("Unexpected trial state")
        state
    end
    if trial !== nothing
        archived = boundary
        boundary = read_trial()
        (boundary.time,boundary.time_lo)==(archived.time,archived.time_lo) ||
            error("Trial missed the original clock")
        # The next archived state belongs to the original solver.
        # Compare independent continuations of this trial instead.
        expected = nothing
    end
    L = Experiment.check_layout(initial,cfg)
    function workspace()
        lines = H2Coupling(tables,initial.nz)
        check_h2_mode(initial,cfg,lines)
        nk = NKWorkspace(L.neqn,initial.nz+1;max_gmres=cfg.solver.gmres_max_iter)
        (;lines,nk,stage=copy(initial))
    end
    mkdir(out)
    function advance!(label,s,w,reference; target=Inf)
        gm,transfers,reuses = w.nk.gmres_total,w.lines.transfers,w.lines.reuses
        # Use the same output mechanism as the run's own experiment driver.
        options = if hasproperty(s,:time_lo)
            (;target)
        else
            (;dt_cap=Experiment.target_cap(s.time,target,s.dt_next,cfg.solver.dt_min))
        end
        result = advance_step!(s,w.nk,cfg,bc,L;lines=w.lines,options...,st_g_out=w.stage)
        result.ok && result.mode == :trbdf2 || error("Unsuccessful TR-BDF2 replay for $label")
        reference === nothing && return result
        tail = hasproperty(s,:time_lo) ? (;time_lo_s=s.time_lo) : (;)
        row = (;label,step=s.step,time_s=s.time,tail...,dt_s=s.dt,exact=isequal(s,reference),
               newton=result.niters,gmres=w.nk.gmres_total-gm,
               transfers=w.lines.transfers-transfers,reuses=w.lines.reuses-reuses,
               result.h2.escaped_erg,result.h2.held_erg,
               max_abs_E=maximum(abs,s.E-reference.E),max_abs_F=maximum(abs,s.F-reference.F))
        Experiment.append_row(joinpath(out,"restart.csv"),row)
        println(row)
        flush(stdout)
        result
    end
    warm = workspace()
    s = copy(initial)
    # Reproduce the requested output cap only on the approach. Let the
    # controller select the next duration in both copies independently.
    advance!("approach",s,warm,boundary;target=trial === nothing ? boundary.time : Inf)
    isequal(s,boundary) || error("Cannot reproduce the published output")
    frame = explorer_frame(s,cfg;bc,L,lines=warm.lines)
    isequal(s,boundary) || error("Observation altered the state")
    uninterrupted = advance!("retained",s,warm,expected)
    t = trial === nothing ? read_state(step) : read_trial()
    if trial !== nothing
        isequal(t,boundary) && !iszero(t.ir_lo) || error("Changed trial or missing remainder")
        expected = copy(s)
    end
    restarted = advance!("fresh",t,workspace(),expected)
    verify_cloud_inputs(root,manifest,step-1,step+1)
    isequal(s,t) && isequal(t,expected) || error("Restart or published state mismatch")
    isequal(uninterrupted,restarted) || error("Stage results differ after restart")
    if trial !== nothing
        fresh = explorer_frame(boundary,cfg;bc,L,lines=workspace().lines)
        isequal(frame.fields,fresh.fields) && isequal(frame.scal_names,fresh.scal_names) &&
            isequal(frame.scalars,fresh.scalars) || error("Fresh explorer frame differs")
        isequal(boundary,read_trial()) || error("Observation altered the saved trial")
        println("Matched ",length(frame.fields)," radial fields and ",length(frame.scalars)," scalars")
        save_checkpoint(joinpath(out,"continued.h5"),s,cfg)
    end
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    secant = length(ARGS)==7 && ARGS[7]=="--secant"
    length(ARGS) in (5,6) || secant || error("Expected TABLES RUN PREFIX STEP NEW_DIR [FREE_TRIAL_CHECKPOINT [--secant]]")
    check_cloud_restart(replay_tables(ARGS[1],ARGS[2]),ARGS[2],ARGS[3],parse(Int,ARGS[4]),ARGS[5];
                        trial=length(ARGS)>=6 ? ARGS[6] : nothing,secant)
end
