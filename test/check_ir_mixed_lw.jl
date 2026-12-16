# Use the original solver for this independent endpoint test. The
# time-dependent IR rows are checked separately by the angular replay.
include("check_lw_native.jl")

function mixed_faces(lit,root,pin,schedule,project,original,trial,out)
    verify_cloud_inputs(root,pin,0,23)
    _,cfg,bc=Experiment.restore(root;exact_runtime=true)
    replay_tables(lit,cfg)
    base=stream_contract(root,pin,schedule,128,true)
    methods=("ir_mixed_trial.jl","ir_mixed_increment.jl","ir_mixed_response.jl",
             "ir_transport_power.jl","stream_scatter_adaptive.jl",
             "ir_scatter_acceleration.jl","stream_mixed_probe.jl")
    base=method_contract(base,methods)
    base["format"]="titan-mixed-characteristics-v1"
    parent=joinpath(@__DIR__,"..","docs","verification","z19-ion-secant","characteristics",
                    "coupled","restart","through230","checkpoint-230")
    base["ancestor"]=Experiment.digest(joinpath(parent,"stream.h5"))
    special=method_contract(native_contract(base,project,parent),("ir_mixed_lw.jl",))
    mkdir(out)
    steps=energy_rows(joinpath(trial,"steps.csv"))
    @assert !isempty(steps)
    for (n,row) in enumerate(steps)
        k=230+n
        @assert k==parse(Int,row.step)
        for (mode,folder,contract) in ((:original,original,base),(:native,trial,special))
            state=native_trial(folder,k,contract)
            st=state.st
            @assert state.cfg==cfg && st.step==k
            faces=check_lw(out,k,mode,st,cfg,bc)
            @assert all(x->x.bath==0 && isfinite(x.relative),faces)
            Experiment.append_row(joinpath(out,"clocks.csv"),(;mode,step=k,st.time,st.time_lo,st.dt))
        end
    end
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    length(ARGS)==8 || error("Expected TABLES RUN PIN SCHEDULE LW_PROJECT ORIGINAL TRIAL NEW_DIR")
    mixed_faces(ARGS...)
end
