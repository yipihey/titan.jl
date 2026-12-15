# Independent native restart and fixed-duration comparison at the end
# of the conditional LW path. The starting checkpoint must be identical.
include("check_stream_lw_chain.jl")

function check_refinement(lit,root,pin,schedule,series,leg,out,target,branches)
    verify_cloud_inputs(root,pin,0,23)
    base=stream_contract(root,pin,schedule,128,true)
    _,cfg,bc=Experiment.restore(root;exact_runtime=true)
    replay_tables(lit,cfg)
    function path(dir)
        contract=method_contract(chain_contract(base,dir,cfg),("cloud_lw_chain.jl",))
        merge!(contract["trial"],Dict("steps"=>Experiment.digest(joinpath(series,"steps.csv")),
                                       "target"=>target))
        contract
    end
    records=energy_rows(joinpath(leg,"steps.csv"))
    k=parse(Int,last(records).step)
    contract=path(leg)
    seed=native_trial(leg,k-1,contract)
    geo=Rays.geometry(seed.st.r)
    mkdir(out)
    reference=inspect_path(out,k,:original,leg,contract,seed,geo,1)
    ref=reference.state.st
    target_row=only(r for r in energy_rows(joinpath(series,"steps.csv")) if parse(Int,r.step)==target)
    @assert (ref.time,ref.time_lo)==parse.(Float64,(target_row.time,target_row.time_lo))
    check_lw(out,k,:original,ref,cfg,bc)
    previous=reference
    for (i,dir) in enumerate(branches)
        n=2^(i-1)
        mode=Symbol("split",string(n))
        trial=path(dir)
        @assert trial==contract
        if n>1
            trial=method_contract(trial,("cloud_lw_refine_chain.jl",))
            trial["trial"]["subdivisions"]=n
        end
        result=inspect_leg(out,dir,trial,seed,geo,mode,cfg,bc)
        rows=energy_rows(joinpath(dir,"steps.csv"))
        @assert length(rows)==n && all(r->parse(Float64,r.dt)==ref.dt/n,rows)
        if n==1
            @assert only(rows)==last(records)
            compare_material(native_trial(leg,k,contract),native_trial(dir,k,trial))
            profile(folder)=h5open(read,joinpath(folder,"step-$k.h5"))
            @assert isequal(profile(dir),profile(leg))
        end
        matched(out,k,previous===reference ? :original : Symbol("split",string(n÷2)),previous,mode,result)
        previous=result
    end
    verify_cloud_inputs(root,pin,0,23)
end

length(ARGS) in 9:11 || error("Expected TABLES RUN PIN SCHEDULE SERIES PATH OUT TARGET RESTART [HALF [QUARTER]]")
check_refinement(ARGS[1:7]...,parse(Int,ARGS[8]),ARGS[9:end])
