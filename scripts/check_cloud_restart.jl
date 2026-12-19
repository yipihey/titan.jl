# Compare retaining the nonlinear and transfer workspaces with a fresh
# restart at a published output time. The original run stays read-only.
# Usage: julia --project=SOLVER scripts/check_cloud_restart.jl TABLES RUN PREFIX STEP NEW_DIR
using Titan
using Titan.NewtonKrylov: NKWorkspace
using Titan.Trbdf2: H2Coupling, advance_step!, check_h2_mode
using Titan.ExplorerFrame: explorer_frame
using Printf: @sprintf
include(joinpath(dirname(Base.active_project()),"scripts","experiment.jl"))
include("replay_tables.jl")
include("verified_cloud.jl")

function check_cloud_restart(tables,root,manifest,step,out)
    latest,cfg,bc = Experiment.restore(root;exact_runtime=true)
    1 <= step < latest.step || error("Need published neighbours on both sides of the restart")
    verify_cloud_inputs(root,manifest,step-1,step+1)
    function read_state(i)
        s,c = load_checkpoint(joinpath(root,"ck",@sprintf("ck_%09d.h5",i)))
        c == cfg && s.step == i && s.r == latest.r || error("Inconsistent fixed-grid checkpoint")
        s
    end
    initial,boundary,expected = read_state.(step-1:step+1)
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
    advance!("approach",s,warm,boundary;target=boundary.time)
    isequal(s,boundary) || error("Cannot reproduce the published output")
    explorer_frame(s,cfg;bc,L,lines=warm.lines)
    isequal(s,boundary) || error("Observation altered the state")
    uninterrupted = advance!("retained",s,warm,expected)
    t = read_state(step)
    restarted = advance!("fresh",t,workspace(),expected)
    verify_cloud_inputs(root,manifest,step-1,step+1)
    isequal(s,t) && isequal(t,expected) || error("Restart or published state mismatch")
    isequal(uninterrupted,restarted) || error("Stage results differ after restart")
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    length(ARGS)==5 || error("Expected TABLES RUN PREFIX STEP NEW_DIR")
    check_cloud_restart(replay_tables(ARGS[1],ARGS[2]),ARGS[2],ARGS[3],parse(Int,ARGS[4]),ARGS[5])
end
