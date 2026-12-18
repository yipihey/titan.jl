# Offline only. The TR state has no continuation clock.
include("../scripts/refine_cloud_step.jl")
include("../scripts/verified_cloud.jl")
include("../scripts/cloud_window_steps.jl")
using LinearAlgebra: BLAS

function capture_grid(lit,window,out,parts)
    root = joinpath(window,"cloud")
    case = joinpath(window,"precision")
    initial,cfg = Titan.load_checkpoint(joinpath(case,"initial.h5"))
    n = initial.step
    @assert n==1042 && cfg.radiation.compensated_exchange && cfg.radiation.reconstruct_ir
    @assert ispow2(parts) && parts>=1
    verify_cloud_inputs(root,joinpath(root,"pin","prefix.sha256"),n:n+2)
    bc = Experiment.read_boundary(joinpath(root,"boundary.toml"))
    dt = initial.dt_next
    goals = [Titan.State.clock_after(_clock(initial)...,dt*(i/parts)) for i in 1:parts]
    function record(stage,s,L,lines,res,ledger)
        i = s.step-n
        # Multiplication by a non-power-of-two index rounds each target
        # independently. Compare exact clocks, not nominal step widths.
        @assert _clock(s)==goals[i] && stage.step==s.step-1
        if parts<=4
            target,c = Titan.load_checkpoint(joinpath(case,string(parts),"trial-$(s.step).h5"))
            @assert c==cfg && isequal(s,target)
        end
        save_checkpoint(joinpath(out,"tr-only-$i.h5"),stage,cfg)
    end
    state = copy(initial)
    advance_window(lit,root,mkdir(out),state,cfg,bc,goals,_->false;record_thermal=true,observe_stage=record)
    @assert state.step==n+parts && _clock(state)==last(goals)
    if parts<=4
        for f in ("sequence.csv","radiation.csv")
            @assert read(joinpath(out,f))==read(joinpath(case,string(parts),f))
        end
    end
    println("Verified grid ",parts)
end

@assert Base.isprecompiled(Base.PkgId(Titan)) && BLAS.get_num_threads()==Threads.nthreads()==1
lit,window,base=ARGS[1:3]
for grid in ARGS[4:end]
    capture_grid(lit,window,joinpath(base,grid),parse(Int,grid))
end
