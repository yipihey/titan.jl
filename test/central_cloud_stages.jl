# Save accepted stage temperatures, line losses and actual combined
# energy rows for comparison against reassembly from the checkpoints.
include("../scripts/refine_cloud_step.jl")
include("../scripts/verified_cloud.jl")
include("../scripts/cloud_window_steps.jl")
include("../scripts/cloud_gas_rows.jl")
using LinearAlgebra: BLAS

const losses = Dict{Float64,Vector{Float64}}()
function observe_lines()
    file,src = pinned_method(joinpath(pkgdir(Titan),"src/solver/H2Coupling.jl"),"_solve_stage!";
        arguments="lines::H2Coupling",
        supported=("e1fee1f7f52f0a9cf920f9f96a8f70d14a880790b666033e72b5028600eee721",))
    anchor="status.converged || return status\n            if θ == 1"
    @assert count(anchor,src)==1
    replacement="""status.converged || return status
                Main.losses[θ] = sink[:h2_volume] .* sink[:h2_loss]
                if θ == 1"""
    Base.include_string(Titan.Trbdf2,replace(src,anchor=>replacement),file)
end

function collect_cloud(lit,root,out)
    pin = joinpath(root,"pin","prefix.sha256")
    stop,cfg,bc = verified_replay_context(root,pin,1495:1496)
    initial = archived_cloud_state(root,cfg,1495)
    @assert iszero(first(initial.r)) && Titan.State.clock_after(_clock(initial)...,stop.dt)==_clock(stop)
    mkdir(out)
    for n in (1,2,4)
        dir = mkdir(joinpath(out,string(n)))
        goals = [Titan.State.clock_after(_clock(initial)...,stop.dt*i/n) for i in 1:n]
        @assert last(goals)==_clock(stop)
        function record(mid,b,L,lines,res,budget)
            save_checkpoint(joinpath(dir,"tr-$(b.step).h5"),mid,cfg)
            for (j,theta,balance,rows) in ((1,0.5,res.h2.midpoint,lines.midpoint_rows),
                                            (2,1.,res.h2.endpoint,lines.endpoint_rows))
                held = pop!(losses,theta)
                @assert sum(held)==balance.held
                for k in 1:b.nz
                    Experiment.append_row(joinpath(dir,"held.csv"),
                        (;step=b.step,j,k,loss=held[k],residual=rows[(k-1)*L.neqn+L.it]))
                end
            end
        end
        state = copy(initial)
        advance_window(lit,root,dir,state,cfg,bc,goals,_->n==1;observe_stage=record)
        @assert _clock(state)==_clock(stop)
    end
    verify_cloud_inputs(root,pin,1495:1496)
end

@assert Threads.nthreads()==BLAS.get_num_threads()==1
observe_lines()
Base.invokelatest(collect_cloud,ARGS...)
