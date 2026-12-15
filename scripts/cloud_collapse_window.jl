# Offline proposal experiment. Preserve the solver controller in every checkpoint.
include("cloud_saved_stages.jl")
include("cloud_window_steps.jl")
include("cloud_h2_proposal.jl")

function collapse_window(lit,root,pin,out,anchor,stop; molecular=false)
    1 <= anchor < stop || error("Expected anchor before final step")
    verify_cloud_inputs(root,pin,anchor-1,stop)
    _,cfg,bc = Experiment.restore(root;exact_runtime=true)
    state = archived_cloud_state(root,cfg,anchor-1)
    goals = [_clock(archived_cloud_state(root,cfg,k)) for k in (anchor,stop)]
    function predict(prev,stage,s,res)
        # Compare with the unweighted cell-one term in estimate_error.
        # Require an exact match so a different leading equation or a
        # reduced core weight cannot normally trigger this predictor.
        before,after = prev.rho[1],s.rho[1]
        mid = res.mode == :trbdf2 ? stage.rho[1] : NaN
        core = (1-GAMMA)/3 * abs((log(after)-log(mid)) * inv(1-GAMMA) -
                                 (log(mid)-log(before)) * inv(GAMMA)) / cfg.solver.dterr_rtol
        # Keep the fractional step on a local rho^(-1/2) clock, with
        # the ordinary quadratic curvature controller's safety factor.
        limit = if after > before && core == res.err_est && core > 0
            max(cfg.solver.dt_min,s.dt * sqrt(before/after) * (0.9/sqrt(core)))
        else
            Inf
        end
        Experiment.append_row(joinpath(out,"collapse.csv"),(;step=s.step,before,mid,after,core,limit))
        limit
    end
    proposal = molecular ? molecular_predictor(cfg,out) : predict
    advance_window(lit,root,mkdir(out),state,cfg,bc,goals,==(1);allow_be=true,next_cap=proposal)
    verify_cloud_inputs(root,pin,anchor-1,stop)
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    molecular = length(ARGS)==7 && last(ARGS)=="--molecular"
    length(ARGS)==6 || molecular || error("Expected TABLES RUN PIN NEW_DIR ANCHOR STOP [--molecular]")
    collapse_window(ARGS[1:4]...,parse.(Int,ARGS[5:6])...;molecular)
end
