# Replay successive accepted intervals on their original clocks. Keep
# every substep in the same trajectory, with the same acceptance tests.
using Titan
using LinearAlgebra: BLAS
using Titan.EnergyLedger: check_trbdf2_energy
using Titan.Trbdf2: H2Coupling, advance_step!
include(joinpath(pkgdir(Titan),"scripts","experiment.jl"))
include("../scripts/replay_tables.jl")
include("../scripts/verified_cloud.jl")
include("../scripts/cloud_refinement.jl")
include("../scripts/cloud_window_steps.jl")
include("lw_error_terms.jl")

function replay(lit,root,out,start,stop,bins)
    @assert BLAS.get_num_threads()==Threads.nthreads()==1
    @assert bins in (1,2,4) && start<stop
    pin=joinpath(root,"pin","prefix.sha256")
    _,cfg,bc=verified_replay_context(root,pin,start:stop)
    s=archived_cloud_state(root,cfg,start)
    goals=typeof(_clock(s))[]
    clock=_clock(s)
    for k in start+1:stop
        ref=archived_cloud_state(root,cfg,k)
        for _ in 1:bins
            clock=Titan.State.clock_after(clock...,ref.dt/bins)
            push!(goals,clock)
        end
        @assert clock==_clock(ref)
    end
    empty!(history)
    function stage_record(stage,state,L,lines,res,budget)
        save_checkpoint(joinpath(out,"tr-$(state.step).h5"),stage,cfg)
    end
    advance_window(lit,root,mkdir(out),s,cfg,bc,goals,_->bins==1;
                   record_thermal=true,observe_stage=stage_record)
    @assert _clock(s)==last(goals)
    for row in history
        Experiment.append_row(joinpath(out,"peaks.csv"),row)
    end
    verify_cloud_inputs(root,pin,start:stop)
end

install_error_trace()
for bins in ARGS[6:end]
    Base.invokelatest(replay,ARGS[1:2]...,joinpath(ARGS[3],bins),parse.(Int,ARGS[4:5])...,parse(Int,bins))
end
