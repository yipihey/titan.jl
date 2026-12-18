# Recreate the most expensive managed endpoint, or resume a saved adaptive trial.
include("compensated_exchange.jl")

function verify(lit,root,source,out)
    @assert Base.isprecompiled(Base.PkgId(Titan)) && Threads.nthreads()==BLAS.get_num_threads()==1
    pin=joinpath(root,"pin","prefix.sha256")
    stop,base,bc=verified_replay_context(root,pin,1042:1059)
    mkdir(out)
    if source=="original"
        a=archived_cloud_state(root,base,1058)
        advance_window(lit,root,out,a,base,bc,[_clock(stop)],_->true;record_thermal=true)
        @assert isequal(a,stop)
        println("verified original endpoint")
    else
        # After the two longest initial proposals, rebuild the solver
        # workspace and all line caches. Do not carry an artificial time cap.
        step=1044
        file(i)=joinpath(source,"trial-$i.h5")
        a,cfg=Titan.load_checkpoint(file(step))
        @assert a.step==step && cfg.radiation.compensated_exchange
        advance_window(lit,root,out,a,cfg,bc,[_clock(stop)],_->false;record_thermal=true)
        @assert _clock(a)==_clock(stop)
        for i in step+1:a.step
            @assert isequal(Titan.load_checkpoint(file(i)),Titan.load_checkpoint(joinpath(out,"trial-$i.h5")))
        end
        println("verified restart through ",a.step)
    end
    verify_cloud_inputs(root,pin,1042:1059)
end

verify(ARGS...)
