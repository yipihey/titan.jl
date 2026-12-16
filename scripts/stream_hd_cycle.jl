# Read-only chemistry audit. Evaluate the original diagnostic on accepted
# material states. The transient IR field is not advanced by this reader.
using HDF5
include("cloud_hd_cycle.jl")
include("ir_stream_restart.jl")
include("stream_checkpoint.jl")

function stream_cycle(lit,root,pin,schedule,archive,out)
    verify_cloud_inputs(root,pin,0,23)
    ref,cfg,bc = Experiment.restore(root;exact_runtime=true)
    replay_tables(lit,cfg)
    L = Experiment.check_layout(ref,cfg)
    base = stream_contract(root,pin,schedule,128,true)
    records = readlines(joinpath(archive,"leg","steps.csv"))[2:end]
    isempty(records) && error("No accepted steps")
    mkdir(out)
    for record in records
        step,t,lo = split(record,',')[1:3]
        k = parse(Int,step)
        packet = native_trial(archive,k,base)
        @assert packet.cfg==cfg && packet.st.step==k
        @assert (packet.st.time,packet.st.time_lo)==parse.(Float64,(t,lo))
        row=central_cycle(packet.st,cfg,bc,L;rounding=joinpath(out,"rounding.csv"))
        Experiment.append_row(joinpath(out,"cycle.csv"),row)
    end
    verify_cloud_inputs(root,pin,0,23)
end

length(ARGS)==6 || error("Expected TABLES RUN PIN SCHEDULE ARCHIVE OUT")
stream_cycle(ARGS...)
