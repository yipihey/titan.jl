# Read only verified adaptive IR checkpoints. The separate angular
# replay and full profile audit are required again at packing time.
include("cloud_stream_frames.jl")

function mixed_frames(lit,root,pin,schedule,parent,dir,out,origin,stop)
    verify_cloud_inputs(root,pin,0,23)
    _,cfg,bc=Experiment.restore(root;exact_runtime=true)
    base=stream_contract(root,pin,schedule,128,true)
    contract=mixed_trial_contract(base,origin)
    start=native_trial(parent,origin,base)
    @assert start.cfg==cfg && start.digest==contract["ancestor"] && origin<stop
    previous=start.st
    lines=H2Coupling(replay_tables(lit,cfg),previous.nz)
    mkdir(out)
    Experiment.toml(joinpath(out,"contract.toml"),contract)
    rec=recorder_open(out)
    for k in origin+1:stop
        packet=native_trial(dir,k,contract)
        st=packet.st
        @assert st.step==k && packet.cfg==cfg && previous.r==st.r && st.dt>0
        @assert Titan.State.clock_after(previous.time,previous.time_lo,st.dt)==(st.time,st.time_lo)
        Experiment.check_layout(st,cfg)
        # The recorder reconstructs the line solution, requiring identical
        # H2 populations to those saved by the accepted integration.
        frame=explorer_frame(st,cfg;bc,lines,sink=rec.sink)
        @assert haskey(rec.sink,:h2_sources)
        record_frame!(rec,st,cfg;bc,frame)
        Experiment.append_row(joinpath(out,"checked.csv"),(;step=k,st.time,st.time_lo,st.dt,
            centre_T=st.T[1],centre_rho=st.rho[1],centre_xH2=st.x_chem[I_H2,1],
            angular=packet.data["angular_sha256"],checkpoint=packet.digest,
            profile=Experiment.digest(joinpath(dir,"step-$k.h5"))))
        previous=st
    end
    verify_cloud_inputs(root,pin,0,23)
    for name in ("frames.json","frames.f32","contract.toml","checked.csv")
        Experiment.append_row(joinpath(out,"files.csv"),(;name,sha256=Experiment.digest(joinpath(out,name))))
    end
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    length(ARGS)==9 || error("Expected TABLES RUN PIN SCHEDULE PARENT SERIES NEW_DIR ORIGIN LAST")
    mixed_frames(ARGS[1:7]...,parse.(Int,ARGS[8:9])...)
end
