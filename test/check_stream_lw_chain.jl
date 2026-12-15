# Check each published state starting at the independently audited
# parent. Keep partial trajectories separate from equal-clock results.
include("check_stream_lw_path.jl")

function chain_contract(base,dir,cfg)
    contract=method_contract(path_contract(base,dir,cfg,:original),
        ("cloud_lw_predict.jl","lw_formal_guess.jl","cloud_lw_retry.jl","stream_lw_midpoint.jl"))
    contract["trial"]["divisor"]=1
    contract
end

function check_chain(lit,root,pin,schedule,parent,series,leg,out,target)
    verify_cloud_inputs(root,pin,0,23)
    base=stream_contract(root,pin,schedule,128,true)
    _,cfg,bc=Experiment.restore(root;exact_runtime=true)
    replay_tables(lit,cfg)
    seed=native_trial(parent,73,chain_contract(base,parent,cfg))
    geo=Rays.geometry(seed.st.r)
    contract=method_contract(chain_contract(base,leg,cfg),("cloud_lw_chain.jl",))
    file=joinpath(series,"steps.csv")
    merge!(contract["trial"],Dict("steps"=>Experiment.digest(file),"target"=>target))
    ref=native_trial(series,target,base)
    goal=(ref.st.time,ref.st.time_lo)
    mkdir(out)
    trial=inspect_leg(out,leg,contract,seed,geo,:conditional,cfg,bc)
    st=trial.state.st
    clock=(st.time,st.time_lo)
    @assert clock<=goal
    if clock==goal
        # The trajectory starts from the modified checkpoint at 73.
        # Its elapsed interval differs from the reference. Compare
        # instantaneous states only, never the integrated budgets.
        reference=from_anchor(ref,geo)
        delta=compare_ends(reference,trial.state)
        Experiment.append_row(joinpath(out,"same_clock.csv"),
            (;reference=target,step=st.step,st.time,st.time_lo,
              T_rel=maximum(abs,(st.T.-ref.st.T)./ref.st.T),
              LW_delta=maximum(abs,st.E[3,:].-ref.st.E[3,:]),delta...))
    end
    verify_cloud_inputs(root,pin,0,23)
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    length(ARGS)==9 || error("Expected TABLES RUN PIN SCHEDULE PARENT SERIES PATH OUT TARGET")
    check_chain(ARGS[1:8]...,parse(Int,ARGS[9]))
end
