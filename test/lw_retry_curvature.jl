# Reconstruct accepted error estimates from the stored TR and BDF stages.
include("native_cloud_lw.jl")
include("../scripts/replay_tables.jl")
using LinearAlgebra: BLAS

function audit(lit,root,trial,out)
    @assert BLAS.get_num_threads()==Threads.nthreads()==1 && !ispath(out)
    before,cfg=Titan.load_checkpoint(joinpath(root,"ck","ck_000000633.h5"))
    replay_tables(lit,cfg)
    rows=readlines(joinpath(trial,"steps.csv"))
    columns=split(first(rows),',')
    for row in rows[2:end]
        data=Dict(zip(columns,split(row,',')))
        step=parse(Int,data["step"])
        mid,c=Titan.load_checkpoint(joinpath(trial,"mid-$step.h5"))
        after,d=Titan.load_checkpoint(joinpath(trial,"step-$step.h5"))
        @assert cfg==c==d && step==after.step==before.step+1
        @assert after.dt==parse(Float64,data["dt_s"])
        empty!(history)
        err=Titan.Trbdf2.estimate_error(before,mid,after,cfg;dt=after.dt)
        @assert err==parse(Float64,data["error_estimate"])
        for x in history
            @assert x.step==step
            Experiment.append_row(out,x)
        end
        before=after
    end
end

install_error_trace()
Base.invokelatest(audit,ARGS...)
