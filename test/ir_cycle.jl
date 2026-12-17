# Offline coupled comparison on a fixed mesh. Change only the optional
# history reconstruction in the chosen solver. Keep the stored proposal.
using Titan
using Titan.Config: config_from_dict, config_to_dict
using Titan.Trbdf2: H2Coupling
using Titan.EnergyLedger: check_trbdf2_energy
using LinearAlgebra: BLAS
include(joinpath(pkgdir(Titan),"scripts","experiment.jl"))
include("../scripts/replay_tables.jl")
include("../scripts/verified_cloud.jl")
include("../scripts/cloud_refinement.jl")
include("../scripts/cloud_window_steps.jl")
include("lw_error_terms.jl")

function replay_cycle(lit,root,out,mode,start,stop,restart=nothing)
    @assert Threads.nthreads()==BLAS.get_num_threads()==1 && start<stop
    @assert mode in ("shape","constant","control")
    base=load_config(joinpath(root,"config.toml"))
    @assert base.radiation.matched_ir && base.radiation.transient_ir
    @assert base.solver.correct_thermal_groups && !base.radiation.reconstruct_ir
    bc=Experiment.read_boundary(joinpath(root,"boundary.toml"))
    initial=archived_cloud_state(root,base,start)
    goal=_clock(archived_cloud_state(root,base,stop))
    settings=config_to_dict(base)
    if mode=="shape"
        settings["radiation"]["reconstruct_ir"]=true
    end
    cfg=validate_config(config_from_dict(settings))
    @assert config_to_dict(cfg)==settings
    if !isnothing(restart)
        saved,c=load_checkpoint(restart)
        @assert cfg==c && saved.r==initial.r && _clock(initial)==_clock(saved)
        initial=saved
    end
    mkdir(out)
    function stages(prev,mid,current,res)
        @assert !isempty(history) && history[end].emax==res.err_est
        @assert history[end].dt==current.dt && history[end].step==current.step
        for row in history
            Experiment.append_row(joinpath(out,"errors.csv"),row)
        end
        empty!(history)
        save_checkpoint(joinpath(out,"mid-$(current.step).h5"),mid,cfg)
        return Inf
    end
    # Supply exact comparison epochs only for the native control. The
    # other trials meet a single target and take their own intervening steps.
    control=mode=="control"
    goals=control ? [_clock(archived_cloud_state(root,base,i)) for i in start+1:stop] : [goal]
    advance_window(lit,root,out,initial,cfg,bc,goals,i->control;next_cap=stages,balanced=true)
    @assert _clock(initial)==goal
end

install_error_trace()
@assert length(ARGS) in (6,7)
Base.invokelatest(replay_cycle,ARGS[1:4]...,parse.(Int,ARGS[5:6])...,ARGS[7:end]...)
