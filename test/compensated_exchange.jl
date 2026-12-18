# A branch from a two-half-step retry. Keep the managed inputs read-only.
include("../scripts/refine_cloud_step.jl")
include("../scripts/verified_cloud.jl")
include("../scripts/cloud_window_steps.jl")
using LinearAlgebra: BLAS
using Titan.Config: config_to_dict, config_from_dict

function upgrade(start,base)
    @assert base.radiation.transient_ir && !base.radiation.compensated_exchange
    settings=config_to_dict(base)
    settings["radiation"]["compensated_exchange"]=true
    cfg=config_from_dict(settings)
    @assert cfg!=base && cfg.radiation.compensated_exchange
    s=copy(start)
    # Widen, preserving the represented energy in every group exactly.
    s.E_lo=zeros(size(s.E))
    s.E_lo[1,:]=start.ir_lo
    @assert isequal(s.E,start.E) && isequal(s.ir_lo,start.ir_lo)
    s,cfg
end

function run_case(lit,root,out,n;control_only=false)
    manifest=joinpath(root,"pin","prefix.sha256")
    stop,base,bc=verified_replay_context(root,manifest,n:n+2)
    start=archived_cloud_state(root,base,n)
    mid=archived_cloud_state(root,base,n+1)
    target(f)=Titan.State.clock_after(_clock(start)...,start.dt_next*f)
    @assert mid.dt==stop.dt==start.dt_next/2
    @assert target(.5)==_clock(mid) && target(1.)==_clock(stop)
    mkdir(out)
    # Require exact reproduction of both managed states before doing
    # any trials, including the rejected proposal and the next clock.
    dir=mkdir(joinpath(out,"control"))
    baseline=copy(start)
    advance_window(lit,root,dir,baseline,base,bc,[_clock(mid),_clock(stop)],_->true;record_thermal=true)
    verify_cloud_inputs(root,manifest,n:n+2)
    println("verified control ",n)
    flush(stdout)
    control_only && return
    initial,cfg=upgrade(start,base)
    save_checkpoint(joinpath(out,"initial.h5"),initial,cfg)
    restored,c=Titan.load_checkpoint(joinpath(out,"initial.h5"))
    @assert isequal(restored,initial) && cfg==c
    function check_end(dir,s,cfg)
        state,c=Titan.load_checkpoint(joinpath(dir,"trial-$(s.step).h5"))
        @assert c==cfg && isequal(s,state) && _clock(state)==_clock(stop)
    end
    # Compare identical clocks, then the full proposal without an interior stop.
    for parts in (2,1,4)
        dir=mkdir(joinpath(out,string(parts)))
        s=copy(initial)
        goals=[target(j/parts) for j in 1:parts]
        advance_window(lit,root,dir,s,cfg,bc,goals,_->false;record_thermal=true)
        check_end(dir,s,cfg)
        if parts==2
            half,c=Titan.load_checkpoint(joinpath(dir,"trial-$(n+1).h5"))
            @assert c==cfg && _clock(half)==first(goals)
            restart=mkdir(joinpath(out,"restart"))
            advance_window(lit,root,restart,half,cfg,bc,[last(goals)],_->false;record_thermal=true)
            check_end(restart,half,cfg)
            @assert isequal(s,half)
        end
        println("verified ",parts," intervals")
        flush(stdout)
    end
    verify_cloud_inputs(root,manifest,n:n+2)
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    @assert Base.isprecompiled(Base.PkgId(Titan))
    const control_only=first(ARGS)=="--control-only"
    control_only && popfirst!(ARGS)
    @assert BLAS.get_num_threads()==Threads.nthreads()==1 && length(ARGS)%3==1 && length(ARGS)>1
    for j in 2:3:length(ARGS)
        run_case(ARGS[1],ARGS[j],ARGS[j+1],parse(Int,ARGS[j+2]);control_only)
    end
end
