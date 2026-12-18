# Identify the limiter for a step with a single rejected proposal.
# Trace only in this offline process. The original estimator must be unchanged.
include("../scripts/refine_cloud_step.jl")
include("../scripts/verified_cloud.jl")
include("../scripts/cloud_window_steps.jl")
include("lw_error_terms.jl")
using LinearAlgebra: BLAS

function retry(lit,root,out,last="1091")
    @assert Threads.nthreads()==BLAS.get_num_threads()==1
    step=parse(Int,last)
    manifest=joinpath(root,"pin","prefix.sha256")
    stop,cfg,bc=verified_replay_context(root,manifest,step-1:step)
    a=archived_cloud_state(root,cfg,step-1)
    proposal=a.dt_next
    advance_window(lit,root,mkdir(out),a,cfg,bc,[_clock(stop)],_->true)
    @assert isequal(a,stop)
    @assert unique(r.dt for r in history)==[proposal,a.dt]
    for r in history
        @assert r.step==step && (r.emax>r.limit)==(r.dt!=a.dt)
        Experiment.append_row(joinpath(out,"peaks.csv"),r)
    end
end

install_error_trace()
Base.invokelatest(retry,ARGS...)
