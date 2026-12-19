# Rebuild the complete workspace in a fresh process. Reconstruct each
# subdivision from the original input and duration, never from future
# trial states. Keep the H2 transfer cache cold on the first resumed step.
include("formation_line_trial.jl")

function resume_lines(lit,root,reference,out)
    @assert Threads.nthreads()==BLAS.get_num_threads()==1
    pin = joinpath(root,"pin","prefix.sha256")
    stop,cfg,bc = verified_replay_context(root,pin,1651:1652)
    start = archived_cloud_state(root,cfg,1651)
    mkdir(out)
    for n in (4,2)
        source = joinpath(reference,"n$n")
        dest = mkdir(joinpath(out,"n$n"))
        at = _clock(start)
        times = [at=Titan.State.clock_after(at...,stop.dt/n) for _ in 1:n]
        a,c = load_checkpoint(joinpath(source,"trial-1652.h5"))
        @assert c==cfg && a.step==1652 && _clock(a)==first(times) && last(times)==_clock(stop)
        empty!(history)
        @assert isempty(losses)
        function record(mid,b,L,lines,res,ledger)
            save_checkpoint(joinpath(dest,"tr-$(b.step).h5"),mid,cfg)
            record_lines(dest,b,L,lines,res)
        end
        advance_window(lit,root,dest,a,cfg,bc,times[2:end],_->false;
                       observe_stage=record,record_thermal=true)
        @assert a.step==1651+n && _clock(a)==_clock(stop)
        for r in history
            Experiment.append_row(joinpath(dest,"peaks.csv"),r)
        end
        for step in 1653:a.step, label in ("tr","trial")
            name = "$label-$step.h5"
            @assert isequal(load_checkpoint(joinpath(source,name)),load_checkpoint(joinpath(dest,name)))
            println("Identical restart n=$n $name")
        end
        verify_cloud_inputs(root,pin,1651:1652)
    end
end

install_trial()
Base.invokelatest(resume_lines,ARGS...)
