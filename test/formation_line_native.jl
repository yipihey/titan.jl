# Compare the integrated solver to the original cloud and to the seven
# process-local arithmetic trials. Run with --project pointing at the
# integrated solver and with the verification checkout as the working tree.
include("../scripts/refine_cloud_step.jl")
include("../scripts/verified_cloud.jl")
include("../scripts/cloud_window_steps.jl")
using LinearAlgebra: BLAS

module Native
using Titan
include(joinpath(pkgdir(Titan),"scripts","experiment.jl"))
end

function native_checks(lit,root,source,out)
    @assert Threads.nthreads()==BLAS.get_num_threads()==1
    pin = joinpath(root,"pin","prefix.sha256")
    stop,cfg,bc = verified_replay_context(root,pin,1651:1652)
    start = archived_cloud_state(root,cfg,1651)
    @assert !cfg.solver.compensated_atomic_lines && cfg.radiation.compensated_exchange
    mkdir(out)
    dir = mkdir(joinpath(out,"control"))
    base = copy(start)
    advance_window(lit,root,dir,base,cfg,bc,[_clock(stop)],_->true;record_thermal=true)
    @assert isequal(base,stop)
    println("Original setting reproduced 1652")
    trial = Native.Experiment.widen_storage((;st=start,cfg,bc),false,false;atomic_lines=true)
    expected = Titan.Config.config_to_dict(cfg)
    expected["solver"]["compensated_atomic_lines"] = true
    @assert isequal(start,trial.st) && Titan.Config.config_to_dict(trial.cfg)==expected
    for n in (1,2,4)
        ref = joinpath(source,"n$n")
        dest = mkdir(joinpath(out,"n$n"))
        at = _clock(start)
        times = [at=Titan.State.clock_after(at...,stop.dt/n) for _ in 1:n]
        a = copy(start)
        function record(mid,b,L,lines,res,ledger)
            save_checkpoint(joinpath(dest,"tr-$(b.step).h5"),mid,trial.cfg)
        end
        advance_window(lit,root,dest,a,trial.cfg,bc,times,_->false;
                       observe_stage=record,record_thermal=true)
        @assert a.step==1651+n && _clock(a)==_clock(stop)
        for step in 1652:a.step, label in ("tr","trial")
            name = "$label-$step.h5"
            x,c = load_checkpoint(joinpath(ref,name))
            y,d = load_checkpoint(joinpath(dest,name))
            @assert c==cfg && d==trial.cfg && isequal(x,y)
            println("Identical native n=$n $name")
        end
        for file in ("radiation.csv","sequence.csv")
            @assert read(joinpath(ref,file))==read(joinpath(dest,file))
        end
        verify_cloud_inputs(root,pin,1651:1652)
    end
end

if abspath(PROGRAM_FILE)==@__FILE__
    native_checks(ARGS...)
end
