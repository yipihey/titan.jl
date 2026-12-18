include("../scripts/refine_cloud_step.jl")
include("../scripts/verified_cloud.jl")
include("../scripts/cloud_window_steps.jl")
include("inverse_area_trial.jl")

const density_cases = (("control",false,1),("area",true,1),("half",true,2),("reference",false,2))

function replay_density(lit,root,out,step;cases=density_cases,settings=(name,cfg)->cfg,capture=nothing)
    pin = joinpath(root,"pin","prefix.sha256")
    stop,base,bc = verified_replay_context(root,pin,step-1:step)
    start = archived_cloud_state(root,base,step-1)
    @assert base.hydro.compatible_gravity_work && base.mesh.geometry===:spherical
    @assert base.mesh.mode===:eulerian && base.mesh.regular_centre && start.r[1]==0
    @assert Titan.State.clock_after(_clock(start)...,stop.dt)==_clock(stop)
    mkdir(out)
    for (name,trial,bins) in cases
        cfg = settings(name,base)
        inverse_area_trial[] = trial
        dir = mkdir(joinpath(out,name))
        goals = [Titan.State.clock_after(_clock(start)...,stop.dt*i/bins) for i in 1:bins]
        @assert last(goals)==_clock(stop)
        function record(mid,b,L,lines,res,budget)
            save_checkpoint(joinpath(dir,"tr-$(b.step).h5"),mid,cfg)
            isnothing(capture) || capture(dir,b,L,lines,res)
        end
        s = copy(start)
        advance_window(lit,root,dir,s,cfg,bc,goals,_->name=="control";observe_stage=record)
        @assert _clock(s)==_clock(stop)
        println("Finished ",name)
        flush(stdout)
    end
    verify_cloud_inputs(root,pin,step-1:step)
end

if abspath(PROGRAM_FILE)==@__FILE__
    @assert Threads.nthreads()==BLAS.get_num_threads()==1
    install_density()
    Base.invokelatest(replay_density,ARGS[1:3]...,parse(Int,ARGS[4]))
end
