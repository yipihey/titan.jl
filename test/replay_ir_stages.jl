# Rebuild the intermediate states from the stored adaptive schedule. Require
# every endpoint (including ray history and controller) to reproduce exactly.
include("../scripts/refine_cloud_step.jl")
include("../scripts/verified_cloud.jl")
include("../scripts/cloud_window_steps.jl")
using LinearAlgebra: BLAS

function replay_stages(lit,root,out,start,finish,parts...)
    window = joinpath(root,"window")
    pin = joinpath(window,"pin","prefix.sha256")
    stop,cfg,bc = verified_replay_context(window,pin,start:finish)
    initial = archived_cloud_state(window,cfg,start)
    for bins in parts
        name = bins==1 ? "adaptive" : "grid$bins"
        dir = mkdir(joinpath(out,name))
        source = joinpath(root,name)
        times = [_clock(stop)]
        if bins!=1
            times = accepted_clocks(joinpath(root,"adaptive","sequence.csv"),initial,
                                    times,1;subdivide=bins,warmup=false)
        end
        function record(mid,s,L,lines,res,budget)
            ref,c = load_checkpoint(joinpath(source,"trial-$(s.step).h5"))
            @assert cfg==c && isequal(s,ref)
            save_checkpoint(joinpath(dir,"tr-$(s.step).h5"),mid,cfg)
        end
        state = copy(initial)
        advance_window(lit,window,dir,state,cfg,bc,times,_->false;
                       record_thermal=true,observe_stage=record)
        @assert read(joinpath(dir,"sequence.csv"))==read(joinpath(source,"sequence.csv"))
    end
    verify_cloud_inputs(window,pin,start:finish)
end

@assert BLAS.get_num_threads()==Threads.nthreads()==1
replay_stages(ARGS[1:3]...,parse.(Int,ARGS[4:end])...)
