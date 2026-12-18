include("../scripts/refine_cloud_step.jl")
include("../scripts/verified_cloud.jl")
include("../scripts/cloud_window_steps.jl")
include("../scripts/cloud_gas_rows.jl")
include("ir_projection_record.jl")
using LinearAlgebra: BLAS

function capture(lit,root,out,step=1396)
    pin=joinpath(root,"pin","prefix.sha256")
    stop,cfg,bc=verified_replay_context(root,pin,step-1:step)
    s=archived_cloud_state(root,cfg,step-1)
    advance_window(lit,root,mkdir(out),s,cfg,bc,[_clock(stop)],_->true)
    @assert isequal(s,stop)
    checkpoint=joinpath(root,@sprintf("ck/ck_%09d.h5",step))
    write_projection(out,s,checkpoint)
    verify_cloud_inputs(root,pin,step-1:step)
end

@assert BLAS.get_num_threads()==Threads.nthreads()==1
install_recorder()
@assert length(ARGS) in (3,4)
Base.invokelatest(capture,ARGS[1:3]...,parse.(Int,ARGS[4:end])...)
