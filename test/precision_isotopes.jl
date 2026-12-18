# Offline only. Reuse the first two complete quartered intervals from Run 99.
# The process-local arithmetic changes are absent from checkpoint metadata.
if basename(last(ARGS))=="corrected"
    include("trial_hot_polish.jl")
else
    include("compensated_exchange.jl")
end
include("isotope_arithmetic.jl")

function trial(lit,root,out)
    @assert BLAS.get_num_threads()==Threads.nthreads()==1
    manifest=joinpath(root,"pin","prefix.sha256")
    stop,cfg,bc=verified_replay_context(root,manifest,1059:1061)
    @assert cfg.microphysics.include_deuterium && cfg.microphysics.include_nucnet
    @assert cfg.hydro.gravity==:newtonian && cfg.mesh.mode==:eulerian
    @assert cfg.hydro.compensated_density && cfg.radiation.compensated_exchange
    s=archived_cloud_state(root,cfg,1059)
    t=_clock(s)
    goals=typeof(t)[]
    for k in 1060:1061
        b=archived_cloud_state(root,cfg,k)
        for _ in 1:4
            t=Titan.State.clock_after(t...,b.dt/4)
            push!(goals,t)
        end
        @assert t==_clock(b)
    end
    mkdir(out)
    save_checkpoint(joinpath(out,"initial.h5"),s,cfg)
    advance_window(lit,root,out,s,cfg,bc,goals,_->false;record_thermal=true)
    @assert s.step==1067 && _clock(s)==_clock(stop)
    verify_cloud_inputs(root,manifest,1059:1061)
end

@assert length(ARGS)==3 && Base.isprecompiled(Base.PkgId(Titan))
mode=basename(ARGS[3])
@assert mode in ("factored","shifted","paired","restored","corrected")
mode!="factored" && define_reference(;install=true)
mode!="shifted" && install_factored()
mode in ("restored","corrected") && restore_error_reference()
mode=="corrected" && install_probe(;apply=true)
Base.invokelatest(trial,ARGS...)
if mode=="corrected"
    for row in calls
        Experiment.append_row(joinpath(ARGS[3],"calls.csv"),row)
    end
end
