# Replay the rejected stage inside the complete, unmodified step. Then
# land the reference trajectory at the proposed time using a fresh workspace.
include("thermal_retry_trace.jl")
using Titan.Trbdf2: H2Coupling
using Titan.EnergyLedger: check_trbdf2_energy
include("../scripts/replay_tables.jl")
include("../scripts/verified_cloud.jl")
include("../scripts/cloud_refinement.jl")
include("../scripts/cloud_window_steps.jl")

function control_window(lit,root,out,step;land=true)
    cfg=load_config(joinpath(root,"config.toml"))
    bc=Experiment.read_boundary(joinpath(root,"boundary.toml"))
    st=archived_cloud_state(root,cfg,step)
    target=Titan.State.clock_after(_clock(st)...,st.dt_next)
    mkdir(out)
    next=_clock(archived_cloud_state(root,cfg,step+1))
    advance_window(lit,root,out,st,cfg,bc,[next],_->true;record_thermal=true)
    for (file,rows) in (("returns",endings),("updates",corrections),("gates",gates))
        open(joinpath(out,file*".csv"),"w") do io
            println(io,join(keys(first(rows)),","))
            for r in rows
                println(io,join(values(r),","))
            end
        end
    end

    land || return
    # Use the last archived sample strictly below the comparison time.
    @assert _clock(st)<target
    while true
        after=archived_cloud_state(root,cfg,st.step+1)
        @assert _clock(after)>_clock(st)
        _clock(after)>=target && break
        st=after
    end
    dir=mkdir(joinpath(out,"landing"))
    advance_window(lit,root,dir,st,cfg,bc,[target],_->false)
    @assert _clock(st)==target
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    @assert Base.isprecompiled(Base.PkgId(Titan))
    @assert BLAS.get_num_threads()==Threads.nthreads()==1 && length(ARGS)==4
    install_observer(ARGS[2];transform=trace)
    observe_gates(ARGS[2])
    Base.invokelatest(control_window,ARGS[1:3]...,parse(Int,ARGS[4]))
end
