# Check every published trial from the last original-source window.
# Different subdivisions only admit a state comparison at equal clocks.
include("check_stream_lw_path.jl")

function check_retries(lit,root,pin,schedule,window,trials,out)
    verify_cloud_inputs(root,pin,0,23)
    base=stream_contract(root,pin,schedule,128,true)
    _,cfg,bc=Experiment.restore(root;exact_runtime=true)
    replay_tables(lit,cfg)
    parent=path_contract(base,window,cfg,:original)
    seed=native_trial(window,72,parent)
    geo=Rays.geometry(seed.st.r)
    target=Titan.State.clock_after(seed.st.time,seed.st.time_lo,seed.st.dt_next)
    mkdir(out)
    previous=nothing
    for (name,d) in ((:full,1),(:half,2),(:quarter,4))
        path=joinpath(trials,string(name))
        trial=first(energy_rows(joinpath(path,"proposals.csv")))
        @assert parse(Float64,trial.proposal)==seed.st.dt_next
        @assert parse(Int,trial.divisor)==d
        @assert parse(Float64,trial.dt)==GAMMA*(seed.st.dt_next/d)
        contract=method_contract(path_contract(base,path,cfg,:original),
            ("cloud_lw_predict.jl","lw_formal_guess.jl","cloud_lw_retry.jl","stream_lw_midpoint.jl"))
        contract["trial"]["divisor"]=d
        result=inspect_leg(out,path,contract,seed,geo,name,cfg,bc)
        endpoint=result.state.st
        @assert endpoint.step==72+d && (endpoint.time,endpoint.time_lo)==target
        if !isnothing(previous)
            matched(out,73,previous.name,previous.result,name,result)
        end
        previous=(;name,result)
    end
    verify_cloud_inputs(root,pin,0,23)
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    length(ARGS)==7 || error("Expected TABLES RUN PIN SCHEDULE WINDOW TRIALS OUT")
    check_retries(ARGS...)
end
