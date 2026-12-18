include("../scripts/refine_cloud_step.jl")
include("../scripts/verified_cloud.jl")
include("../scripts/cloud_window_steps.jl")
include("../scripts/cloud_gas_rows.jl")
include("ir_projection_record.jl")
using LinearAlgebra: BLAS

function capture(lit,root,out)
    pin=joinpath(root,"pin","prefix.sha256")
    stop,cfg,bc=verified_replay_context(root,pin,1395:1396)
    s=archived_cloud_state(root,cfg,1395)
    advance_window(lit,root,mkdir(out),s,cfg,bc,[_clock(stop)],_->true)
    @assert isequal(s,stop)
    checkpoint=joinpath(root,"ck","ck_000001396.h5")
    write_projection(out,s,checkpoint)
    verify_cloud_inputs(root,pin,1395:1396)
end

@assert BLAS.get_num_threads()==Threads.nthreads()==1
install_recorder()
Base.invokelatest(capture,ARGS...)
