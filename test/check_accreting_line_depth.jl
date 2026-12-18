# Isolate the line closure tolerance at fixed clocks on an offline refinement.
include("../scripts/refine_cloud_step.jl")
include("../scripts/verified_cloud.jl")
include("../scripts/cloud_window_steps.jl")
using LinearAlgebra: BLAS

function check_depth(lit,root,refined,out,start,stop)
    @assert Threads.nthreads()==BLAS.get_num_threads()==1
    pin=joinpath(root,"pin","prefix.sha256")
    finish,cfg,bc=verified_replay_context(root,pin,1250:1254)
    state(k)=Titan.load_checkpoint(joinpath(refined,"trial-$k.h5"))
    initial,c=state(start)
    @assert c==cfg && initial.step==start && start<stop
    goals=map(start+1:stop) do k
        y,c=state(k)
        @assert y.step==k && c==cfg
        _clock(y)
    end
    @assert last(goals)==_clock(finish)
    mkdir(out)
    for factor in (1,10,100)
        options=Titan.Config.config_to_dict(cfg)
        options["solver"]["h2_coupling_tol"]=cfg.solver.h2_coupling_tol/factor
        trial=Titan.Config.config_from_dict(options)
        factor==1 && @assert trial==cfg
        dir=mkdir(joinpath(out,string(factor)))
        a=copy(initial)
        function record(stage,s,L,lines,res,b)
            @assert start<s.step<=stop && _clock(s)==goals[s.step-start]
            if factor==1
                @assert isequal(s,first(state(s.step)))
            end
            for (name,balance) in ((:tr,res.h2.midpoint),(:bdf,res.h2.endpoint))
                Experiment.append_row(joinpath(dir,"balance.csv"),
                    (;step=s.step,stage=name,tol=trial.solver.h2_coupling_tol,
                      balance.solves,balance.relative,balance.thermal,balance.thermal_zone,
                      balance.held,balance.escaped,balance.first_thermal,balance.predictions))
            end
            for i in eachindex(s.r)
                Experiment.append_row(joinpath(dir,"stage.csv"),
                    (;step=s.step,face=i,r=s.r[i],tr=stage.F[1,i],endpoint=s.F[1,i]))
            end
        end
        advance_window(lit,root,dir,a,trial,bc,goals,_->false;record_thermal=true,observe_stage=record)
        @assert a.step==stop && _clock(a)==last(goals)
    end
    verify_cloud_inputs(root,pin,1250:1254)
end

check_depth(ARGS[1:4]...,parse.(Int,ARGS[5:6])...)
