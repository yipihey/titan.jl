# An uninterrupted candidate solve, either with the archived output clocks
# or with only the final clock as target. Never load intervening states as input.
include("precision_branch_grid.jl")

function window(lit,root,out,schedule,interval)
    @assert BLAS.get_num_threads()==Threads.nthreads()==1
    @assert schedule in ("matched","free") && length(interval)>1
    pin=joinpath(root,"pin","prefix.sha256")
    stop,cfg,bc=verified_replay_context(root,pin,interval)
    start=archived_cloud_state(root,cfg,first(interval))
    @assert cfg.hydro.compensated_density && cfg.radiation.compensated_exchange
    goals=schedule=="free" ? [_clock(stop)] :
        [_clock(archived_cloud_state(root,cfg,k)) for k in Iterators.drop(interval,1)]
    solve_grid(lit,root,out,start,cfg,bc,goals,false,true)
    @assert _clock(start)==_clock(stop)
    verify_cloud_inputs(root,pin,interval)
end

window(ARGS[1:4]...,parse(Int,ARGS[5]):parse(Int,ARGS[6]))
