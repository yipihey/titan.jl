# Replay the first full interval of the independent accretion comparison.
# Only the representation of each stored annular mean changes at the start.
include("ir_coupled_rings.jl")
include("lw_error_terms.jl")

function replay_angles(lit,root,out,p,profile)
    @assert BLAS.get_num_threads()==Threads.nthreads()==1
    pin=joinpath(root,"pin","prefix.sha256")
    last,cfg,bc=verified_replay_context(root,pin,1021:1022)
    first=archived_cloud_state(root,cfg,1021)
    @assert first.dt_next==last.dt && cfg.radiation.ir_rings==1
    replay_tables(lit,cfg)
    trial,settings=initial_rings(first,cfg,bc,p,profile)
    mkdir(out)
    path=joinpath(out,"initial.h5")
    save_checkpoint(path,trial,settings)
    s,c=Titan.load_checkpoint(path)
    @assert isequal(s,trial) && c==settings
    println((;p,profile,segments=size(s.ir_history,1)))
    flush(stdout)
    empty!(history)
    function record(stage,state,L,lines,res,budget)
        save_checkpoint(joinpath(out,"tr-$(state.step).h5"),stage,settings)
    end
    advance_window(lit,root,out,s,settings,bc,[_clock(last)],_->p==1;
                   record_thermal=true,observe_stage=record)
    @assert _clock(s)==_clock(last)
    for row in history
        Experiment.append_row(joinpath(out,"peaks.csv"),row)
    end
    verify_cloud_inputs(root,pin,1021:1022)
end

install_error_trace()
for profile in ARGS[5:end]
    Base.invokelatest(replay_angles,ARGS[1:2]...,joinpath(ARGS[3],ARGS[4]*"-"*profile),
                      parse(Int,ARGS[4]),Symbol(profile))
end
