# Identify the limiter for a step with one rejected proposal or none.
# Trace only in this offline process. The original estimator must be unchanged.
include("../scripts/refine_cloud_step.jl")
include("../scripts/verified_cloud.jl")
include("../scripts/cloud_window_steps.jl")
include("lw_error_terms.jl")
using LinearAlgebra: BLAS

function retry(lit,root,out,target="1091",expect="retry")
    @assert Threads.nthreads()==BLAS.get_num_threads()==1
    @assert expect in ("retry","accepted")
    step=parse(Int,target)
    manifest=joinpath(root,"pin","prefix.sha256")
    stop,cfg,bc=verified_replay_context(root,manifest,step-1:step)
    a=archived_cloud_state(root,cfg,step-1)
    proposal=a.dt_next
    advance_window(lit,root,mkdir(out),a,cfg,bc,[_clock(stop)],_->true)
    @assert isequal(a,stop)
    @assert unique(r.dt for r in history)==(expect=="retry" ? [proposal,a.dt] : [a.dt])
    @assert expect!="accepted" || (proposal==a.dt && a.ctrl.err_prev==last(history).emax)
    for r in history
        @assert r.step==step && (r.emax>r.limit)==(r.dt!=a.dt)
        Experiment.append_row(joinpath(out,"peaks.csv"),r)
    end
end

install_error_trace()
Base.invokelatest(retry,ARGS...)
