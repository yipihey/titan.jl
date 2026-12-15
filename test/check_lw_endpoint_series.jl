# Compare subdivision levels from a single native reference checkpoint.
# Require exact clocks and recompute the group 3 fluxes from each state.
include("check_stream_lw_path.jl")

function verify_series(lit,root,pin,schedule,series,out,start,paths)
    verify_cloud_inputs(root,pin,0,23)
    base=stream_contract(root,pin,schedule,128,true)
    _,cfg,bc=Experiment.restore(root;exact_runtime=true)
    replay_tables(lit,cfg)
    seed=native_trial(series,start-1,base)
    total=seed.st.dt_next
    goal=Titan.State.clock_after(seed.st.time,seed.st.time_lo,total)
    geo=Rays.geometry(seed.st.r)
    mkdir(out)
    previous=nothing
    for (i,path) in enumerate(paths)
        n=2^(i-1)
        mode=Symbol("split",string(n))
        contract=lw_trial_contract(base,path,cfg,:endpoint)
        if n>1
            contract=method_contract(contract,("cloud_lw_endpoint_refine.jl",))
            contract["trial"]["subdivisions"]=n
        end
        result=inspect_leg(out,path,contract,seed,geo,mode,cfg,bc)
        rows=energy_rows(joinpath(path,"steps.csv"))
        @assert length(rows)==n && all(r->parse(Float64,r.dt)==total/n,rows)
        @assert goal==(result.state.st.time,result.state.st.time_lo)
        if !isnothing(previous)
            matched(out,start,Symbol("split",string(n÷2)),previous,mode,result)
        end
        previous=result
    end
    verify_cloud_inputs(root,pin,0,23)
end

length(ARGS) in (9,10) || error("Expected TABLES RUN PIN SCHEDULE REFERENCE OUT FIRST FULL HALF [QUARTER]")
verify_series(ARGS[1:6]...,parse(Int,ARGS[7]),ARGS[8:end])
