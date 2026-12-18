# A process-local HD sensitivity test. Never resume from its output.
abspath(PROGRAM_FILE)==(@__FILE__) || error("Use a separate Julia process")
include("../scripts/refine_cloud_step.jl")
include("../scripts/verified_cloud.jl")
include("../scripts/cloud_window_steps.jl")
include("../scripts/cloud_gas_rows.jl")
using LinearAlgebra: BLAS

const solver = "d8a19c711aa9bcf2eb6a3c188349d1ab57c85deb"

function setup(model)
    pkg = pkgdir(Titan)
    @assert readchomp(`git -C $pkg rev-parse HEAD`)==solver
    @assert isempty(readchomp(`git -C $pkg status --porcelain -- src`))
    model=="control" && return
    model=="association" || error("Unknown sensitivity case")
    # Eliminate the neutral cycle at the existing exchange ratio.
    # Only change the collisional reverse coefficient. Use the same
    # expression in the residual and its automatic derivatives.
    file,body = pinned_method(joinpath(pkg,"src/kinetics/PrimordialNet.jl"),"_deuterium_rates";
        supported=("a7f9d9e052770017aef2b87ee177415efe5935efee48eb1b8ead4cff19d07898",))
    old = "_xexp(lnK_HD, nHD)"
    new = "_xexp(eqk.lnK_H2 + log(hd_k55(T)/hd_k54(T)), nHD)"
    @assert count(old,body)==1
    Base.include_string(Titan.PrimordialNet,"@inline "*replace(body,old=>new),file)
end

function replay(lit,root,out,model,parts)
    @assert Threads.nthreads()==BLAS.get_num_threads()==1
    pin = joinpath(root,"pin","prefix.sha256")
    stop,cfg,bc = verified_replay_context(root,pin,439:440)
    start = archived_cloud_state(root,cfg,439)
    @assert stop.step==440 && start.dt_next==stop.dt
    mkdir(out)
    Experiment.toml(joinpath(out,"branch.toml"),Dict("model"=>model,"solver"=>solver,
        "driver"=>Experiment.digest(@__FILE__),"prefix"=>Experiment.digest(pin)))
    for n in parts
        goals = [Titan.State.clock_after(_clock(start)...,stop.dt*(i/n)) for i=1:n]
        @assert last(goals)==_clock(stop)
        dir = mkdir(joinpath(out,string(n)))
        state = copy(start)
        advance_window(lit,root,dir,state,cfg,bc,goals,i->false;balanced=true,through=start.step+n)
        @assert _clock(state)==_clock(stop)
        @assert isequal(Titan.load_checkpoint(joinpath(dir,"trial-$(state.step).h5")),(state,cfg))
        if model=="control" && n==1
            @assert isequal(state,stop)
        end
        gas = build_old_stage(state,cfg;ir_snapshot=true).p_gas
        for k in eachindex(gas)
            Experiment.append_row(joinpath(dir,"pressure.csv"),
                (;shell=k,r_cm=state.r[k+1],p_gas=gas[k],rho=state.rho[k],T=state.T[k]))
        end
        println("Verified $model over $n steps")
        flush(stdout)
    end
    verify_cloud_inputs(root,pin,439:440)
end

length(ARGS)>=5 || error("Expected TABLES SLICE NEW_DIR control|association PARTS...")
setup(ARGS[4])
Base.invokelatest(replay,ARGS[1:4]...,parse.(Int,ARGS[5:end]))
