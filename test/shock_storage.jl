# Recompute gas energy and isolate sensitivity to the measured isotope drift.
include("precision_storage.jl")

function shock_storage(lit,root,window,out,counts)
    pin=joinpath(root,"pin","prefix.sha256")
    target,cfg,_=verified_replay_context(root,pin,1947:1948)
    start=archived_cloud_state(root,cfg,1947)
    replay_tables(lit,cfg)
    mkdir(out)
    for bins in counts
        dir=joinpath(window,"bins-$bins")
        last,c=load_checkpoint(joinpath(dir,"step-$(1947+bins).h5"))
        @assert c==cfg && _clock(last)==_clock(target)
        write_storage(dir,out,string(bins),start,cfg,false;
                      both=true,table="steps.csv",prefix="step-")
    end
    verify_cloud_inputs(root,pin,1947:1948)
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    define_reference()
    Base.invokelatest(shock_storage,ARGS[1:4]...,parse.(Int,ARGS[5:end]))
end
