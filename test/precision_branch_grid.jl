# Start in a new Julia process from the managed branch checkpoint.
include("../scripts/refine_cloud_step.jl")
include("../scripts/verified_cloud.jl")
include("../scripts/cloud_window_steps.jl")
using LinearAlgebra: BLAS

function grid(lit,root,out,parts,interval=1059:1064;stages=false)
    @assert Base.isprecompiled(Base.PkgId(Titan)) && Threads.nthreads()==BLAS.get_num_threads()==1
    @assert ispow2(parts) && length(interval)>1
    manifest=joinpath(root,"pin","prefix.sha256")
    stop,cfg,bc=verified_replay_context(root,manifest,interval)
    @assert cfg.hydro.compensated_density && cfg.radiation.compensated_exchange
    a=archived_cloud_state(root,cfg,first(interval))
    t=_clock(a)
    goals=typeof(t)[]
    for i in Iterators.drop(interval,1)
        b=archived_cloud_state(root,cfg,i)
        for _ in 1:parts
            t=Titan.State.clock_after(t...,b.dt/parts)
            push!(goals,t)
        end
        @assert t==_clock(b)
    end
    solve_grid(lit,root,out,a,cfg,bc,goals,parts==1,stages)
    @assert _clock(a)==_clock(stop)
    verify_cloud_inputs(root,manifest,interval)
    println("verified grid ",parts," final step ",a.step)
end

function solve_grid(lit,root,out,a,cfg,bc,goals,control,stages)
    # Intermediate states are diagnostics only. They have no restart clock.
    function record(stage,s,L,lines,res,ledger)
        save_checkpoint(joinpath(out,"tr-only-$(s.step).h5"),stage,cfg)
    end
    advance_window(lit,root,mkdir(out),a,cfg,bc,goals,_->control;
                   record_thermal=true,observe_stage=stages ? record : nothing)
    @assert isequal(Titan.load_checkpoint(joinpath(out,"trial-$(a.step).h5")),(a,cfg))
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    if length(ARGS)==4
        grid(ARGS[1:3]...,parse(Int,ARGS[4]))
    else
        @assert length(ARGS)==6
        grid(ARGS[1:3]...,parse(Int,ARGS[4]),parse(Int,ARGS[5]):parse(Int,ARGS[6]);stages=true)
    end
end
