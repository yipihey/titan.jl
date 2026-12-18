# Save accepted stage temperatures, line losses and actual combined
# energy rows for comparison against reassembly from the checkpoints.
include("../scripts/refine_cloud_step.jl")
include("../scripts/verified_cloud.jl")
include("../scripts/cloud_window_steps.jl")
include("held_line_rows.jl")
using LinearAlgebra: BLAS

function collect_cloud(lit,root,out)
    pin = joinpath(root,"pin","prefix.sha256")
    stop,cfg,bc = verified_replay_context(root,pin,1495:1496)
    initial = archived_cloud_state(root,cfg,1495)
    @assert iszero(first(initial.r)) && Titan.State.clock_after(_clock(initial)...,stop.dt)==_clock(stop)
    mkdir(out)
    for n in (1,2,4)
        dir = mkdir(joinpath(out,string(n)))
        goals = [Titan.State.clock_after(_clock(initial)...,stop.dt*i/n) for i in 1:n]
        @assert last(goals)==_clock(stop)
        function record(mid,b,L,lines,res,budget)
            save_checkpoint(joinpath(dir,"tr-$(b.step).h5"),mid,cfg)
            record_lines(dir,b,L,lines,res)
        end
        state = copy(initial)
        advance_window(lit,root,dir,state,cfg,bc,goals,_->n==1;observe_stage=record)
        @assert _clock(state)==_clock(stop)
    end
    verify_cloud_inputs(root,pin,1495:1496)
end

@assert Threads.nthreads()==BLAS.get_num_threads()==1
observe_lines()
Base.invokelatest(collect_cloud,ARGS...)
