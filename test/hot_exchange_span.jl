# Follow one archived clock interval without resetting the trial at intermediate states.
include("compensated_exchange.jl")

function span(lit,root,out,storage,schedule)
    @assert Base.isprecompiled(Base.PkgId(Titan))
    @assert Threads.nthreads()==BLAS.get_num_threads()==1
    @assert storage in ("exchange","density") && schedule in ("matched","free")
    manifest=joinpath(root,"pin","prefix.sha256")
    first,last=1042,1059
    stop,base,bc=verified_replay_context(root,manifest,first:last)
    start=archived_cloud_state(root,base,first)
    s,cfg=upgrade(start,base)
    if storage=="density"
        settings=config_to_dict(cfg)
        settings["hydro"]["compensated_density"]=true
        cfg=config_from_dict(settings)
        @assert isempty(s.rho_lo)
        append!(s.rho_lo,zeros(s.nz))
    end
    goals=schedule=="matched" ? [_clock(archived_cloud_state(root,base,i)) for i in first+1:last] : [_clock(stop)]
    mkdir(out)
    initial=joinpath(out,"initial.h5")
    save_checkpoint(initial,s,cfg)
    trial,c=Titan.load_checkpoint(initial)
    @assert isequal(s,trial) && c==cfg
    println("verified initial state ",storage," ",schedule)
    flush(stdout)
    function record(mid,b,L,lines,res,ledger)
        seq=b.step-first
        goal=searchsortedfirst(goals,_clock(b))
        save_checkpoint(joinpath(out,"tr-only-$seq.h5"),mid,cfg)
        append_stage_rows(out,last,length(goals),goal,seq,b,L,lines,res,ledger)
    end
    advance_window(lit,root,out,trial,cfg,bc,goals,_->false;record_thermal=true,observe_stage=record)
    @assert _clock(trial)==_clock(stop)
    saved,d=Titan.load_checkpoint(joinpath(out,"trial-$(trial.step).h5"))
    @assert isequal(trial,saved) && cfg==d
    verify_cloud_inputs(root,manifest,first:last)
    println("verified endpoint ",storage," ",schedule," ",trial.step)
end

abspath(PROGRAM_FILE)==(@__FILE__) && span(ARGS...)
