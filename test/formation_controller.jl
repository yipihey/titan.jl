# Replay the original accepted step first. Reuse only its time interval
# for the two independent binary refinements. Never edit a saved state.
include("../scripts/refine_cloud_step.jl")
include("../scripts/verified_cloud.jl")
include("../scripts/cloud_window_steps.jl")
include("held_line_rows.jl")
include("lw_error_terms.jl")
using LinearAlgebra: BLAS

function refine_controller(lit,root,out,target="1652";experiment=false)
    @assert Threads.nthreads()==BLAS.get_num_threads()==1
    step = parse(Int,target)
    pin = joinpath(root,"pin","prefix.sha256")
    stop,cfg,bc = verified_replay_context(root,pin,step-1:step)
    start = archived_cloud_state(root,cfg,step-1)
    @assert cfg.mesh.mode==:eulerian && start.r==stop.r && stop.dt==start.dt_next
    goals = [_clock(stop)]
    mkdir(out)
    for n in (1,2,4)
        dir = mkdir(joinpath(out,"n$n"))
        s = copy(start)
        times = n==1 ? goals : accepted_clocks(joinpath(out,"n1","sequence.csv"),
            start,goals,1;subdivide=n,warmup=false)
        empty!(history)
        @assert isempty(losses)
        function record(mid,b,L,lines,res,ledger)
            save_checkpoint(joinpath(dir,"tr-$(b.step).h5"),mid,cfg)
            record_lines(dir,b,L,lines,res)
        end
        control = !experiment && n==1
        advance_window(lit,root,dir,s,cfg,bc,times,_->control;observe_stage=record,
                       record_thermal=experiment)
        @assert !control || isequal(s,stop)
        @assert _clock(s)==_clock(stop) && s.step==start.step+n && s.r==start.r
        @assert count(r->r.family===:T,history)==n
        for r in history
            @assert r.dt==stop.dt/n && r.emax<=r.limit
            Experiment.append_row(joinpath(dir,"peaks.csv"),r)
        end
        verify_cloud_inputs(root,pin,step-1:step)
    end
end

if abspath(PROGRAM_FILE)==@__FILE__
    observe_lines()
    install_error_trace()
    Base.invokelatest(refine_controller,ARGS...)
end
