# Re-evaluate the full pressure and momentum budget and reconstruct
# the radiation and H2 profiles from each accepted cloud checkpoint.
include("../scripts/mixed_support.jl")
using Titan.Trbdf2: H2Coupling
using Titan.ExplorerFrame: recorder_open, explorer_frame, record_frame!
using Titan.Gravity: halo_mass

function replay_core(lit,root,pin,schedule,parent,out,start,stop,legs;continuation=parent)
    verify_cloud_inputs(root,pin,0,23)
    _,cfg,bc=Experiment.restore(root;exact_runtime=true)
    base=mixed_trial_contract(stream_contract(root,pin,schedule,128,true),200)
    initial=native_trial(parent,start,base)
    @assert initial.cfg==cfg && stop>start
    table=replay_tables(lit,cfg)
    mkdir(out)
    for parts in legs
        contract=deepcopy(base)
        dir=parts==1 ? continuation : joinpath(out,"..","x$parts")
        if parts>1
            ref=joinpath(out,"..","ref","steps.csv")
            contract["refinement"]=Dict("reference"=>Experiment.digest(ref),"parts"=>parts,
                "driver"=>Experiment.digest(joinpath(@__DIR__,"../scripts/ir_refine_restart.jl")),
                "restart"=>initial.digest)
        end
        folder=joinpath(out,"x$parts")
        mkdir(folder)
        rec=recorder_open(folder)
        previous=initial.st
        lines=H2Coupling(table,previous.nz)
        Experiment.toml(joinpath(folder,"contract.toml"),contract)
        for n in start+1:start+parts*(stop-start)
            packet=native_trial(dir,n,contract)
            st=packet.st
            @assert st.step==n && packet.cfg==cfg && st.dt>0 && previous.r==st.r
            @assert Titan.State.clock_after(previous.time,previous.time_lo,st.dt)==(st.time,st.time_lo)
            support_rows(st,cfg,bc,Experiment.check_layout(st,cfg),folder)
            frame=explorer_frame(st,cfg;bc,lines,sink=rec.sink)
            @assert haskey(rec.sink,:h2_sources)
            record_frame!(rec,st,cfg;bc,frame)
            Experiment.append_row(joinpath(folder,"sources.csv"),
                (;step=n,checkpoint=packet.digest,origin_u=st.u[1],origin_m=st.m[1],
                  profile=Experiment.digest(joinpath(dir,"step-$n.h5")),angular=packet.data["angular_sha256"]))
            previous=st
        end
        println("Verified profiles for x",parts)
        flush(stdout)
    end
    verify_cloud_inputs(root,pin,0,23)
end
if abspath(PROGRAM_FILE)==(@__FILE__)
    length(ARGS)>=9 || error("Expected TABLES ROOT PIN SCHEDULE PARENT NEW_DIR START STOP PARTS... or --series LEG")
    if ARGS[9]=="--series"
        length(ARGS)==10 || error("Expected --series LEG")
        replay_core(ARGS[1:6]...,parse(Int,ARGS[7]),parse(Int,ARGS[8]),[1];continuation=ARGS[10])
    else
        replay_core(ARGS[1:6]...,parse(Int,ARGS[7]),parse(Int,ARGS[8]),parse.(Int,ARGS[9:end]))
    end
end
