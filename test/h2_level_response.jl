# Offline sensitivity to the bound H2 spectrum in the free energy and
# chemistry. Each call requires a new process. Never resume these branches.
include("../scripts/refine_cloud_step.jl")
include("../scripts/verified_cloud.jl")
include("../scripts/cloud_window_steps.jl")
include("../scripts/h2_partition.jl")
include("../scripts/cloud_colliders.jl")
using LinearAlgebra: BLAS
using ForwardDiff: derivative
using Titan.FreeEnergyEOS: _h2_ep
using Titan.PrimordialNet: equilibrium_constants

function choose_levels(lit,model)
    @assert length(H2_BOUND_LEVELS.E)==length(H2_BOUND_LEVELS.g)==258
    model=="native" && return
    @assert model=="racppk"
    # Install once, before loading any checkpoint or using any equilibrium
    # memo, in this isolated process. Both EOS evaluation paths and the
    # thermal HD proxy use the same level vectors.
    states = racppk_states(lit)
    @assert length(states)==302
    copyto!(resize!(H2_BOUND_LEVELS.E,length(states)),[H_PLANCK*C_LIGHT*v for (v,g) in states])
    copyto!(resize!(H2_BOUND_LEVELS.g,length(states)),[g for (v,g) in states])
end

function record_thermodynamics(out)
    dilute(T)=equilibrium_constants(T,0.,0.,0.,0.,0.,0.,0.;pairs=false,coulomb=false,hs=false).lnK_H2
    for T in 1800.:100.:5000.
        ep = first(_h2_ep(T,0.))
        cv = derivative(t->first(_h2_ep(t,0.)),T)/K_BOLTZ
        # d ln Kp / d ln T = d ln Kn / d ln T + 1 for H2 -> 2 H.
        dlog = T*derivative(dilute,T)
        Experiment.append_row(joinpath(out,"ideal.csv"),(;T,Z=exp(lnZ_H2(T,0.)),ep,cv,
                              logK=dilute(T),dlog))
    end
end

function measure_state(out,s,cfg)
    sp = colliders(s,cfg,1)
    (;nH,nHp,nH2,nHe,nHep,nHepp,ne) = sp
    T = s.T[1]
    eq = equilibrium_constants(T,nH2,nH,nHp,nHe,nHep,nHepp,ne)
    Experiment.append_row(joinpath(out,"core.csv"),(;s.step,T,nH,nH2,nHe,Z=exp(lnZ_H2(T,0.)),
                          ep=first(_h2_ep(T,0.)),logK=eq.lnK_H2))
end

function trial(lit,root,out,model)
    @assert Threads.nthreads()==BLAS.get_num_threads()==1
    solver = pkgdir(Titan)
    version = readchomp(`git -C $solver rev-parse HEAD`)
    @assert version=="6607545c565d626c57a2536a90d3b4e5048c1388"
    @assert isempty(readchomp(`git -C $solver status --porcelain -- src`))
    choose_levels(lit,model)
    pin = joinpath(root,"pin/prefix.sha256")
    stop,cfg,bc = verified_replay_context(root,pin,439:496)
    mkdir(out)
    open(joinpath(out,"branch.toml"),"w") do io
        TOML.print(io,Dict("model"=>model,"driver"=>Experiment.digest(@__FILE__),
                         "solver"=>version,"prefix"=>Experiment.digest(pin)))
    end
    record_thermodynamics(out)
    for i in 439:496
        measure_state(out,archived_cloud_state(root,cfg,i),cfg)
    end
    start = archived_cloud_state(root,cfg,495)
    @assert stop.step==496 && start.dt_next==stop.dt
    for parts in (1,2,4)
        goals = [Titan.State.clock_after(_clock(start)...,stop.dt*(j/parts)) for j=1:parts]
        @assert last(goals)==_clock(stop)
        state=copy(start)
        dir=mkdir(joinpath(out,string(parts)))
        advance_window(lit,root,dir,state,cfg,bc,goals,i->false;balanced=true)
        @assert _clock(state)==_clock(stop)
        @assert isequal(Titan.load_checkpoint(joinpath(dir,"trial-$(state.step).h5")),(state,cfg))
        if parts==1 && model=="native"
            @assert isequal(state,stop)
        end
        println("verified $model $parts")
        flush(stdout)
    end
    verify_cloud_inputs(root,pin,439:496)
end

@assert Base.isprecompiled(Base.PkgId(Titan))
trial(ARGS...)
