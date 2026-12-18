# Identify the first rejected proposal after the managed restart at 1083.
# Trace only in this offline process. The original estimator must be unchanged.
include("../scripts/refine_cloud_step.jl")
include("../scripts/verified_cloud.jl")
include("../scripts/cloud_window_steps.jl")
include("lw_error_terms.jl")
using LinearAlgebra: BLAS

function retry(lit,root,out)
    @assert Threads.nthreads()==BLAS.get_num_threads()==1
    manifest=joinpath(root,"pin","prefix.sha256")
    stop,cfg,bc=verified_replay_context(root,manifest,1090:1091)
    a=archived_cloud_state(root,cfg,1090)
    advance_window(lit,root,mkdir(out),a,cfg,bc,[_clock(stop)],_->true)
    @assert isequal(a,stop)
    @assert unique(r.dt for r in history)==[archived_cloud_state(root,cfg,1090).dt_next,a.dt]
    for r in history
        @assert r.step==1091 && (r.emax>r.limit)==(r.dt!=a.dt)
        Experiment.append_row(joinpath(out,"peaks.csv"),r)
    end
end

install_error_trace()
Base.invokelatest(retry,ARGS...)
