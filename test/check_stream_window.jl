# Check the first material state and the full history at a matched
# final clock. One invocation for each independent trial.
include("check_stream_energy.jl")

function window(lit,root,pin,schedule,series,trial,out,mode,target)
    verify_cloud_inputs(root,pin,0,23)
    base=stream_contract(root,pin,schedule,128,true)
    _,cfg,bc=Experiment.restore(root;exact_runtime=true)
    replay_tables(lit,cfg)
    records=energy_rows(joinpath(trial,"steps.csv"))
    start=parse(Int,first(records).step)
    seed=native_trial(series,start-1,base)
    geo=Rays.geometry(seed.st.r)
    mkdir(out)
    if mode==:growth
        contract=method_contract(base,("cloud_stream_growth.jl","cloud_stream_growth_window.jl",
                                       "cloud_error_terms.jl","cloud_refinement.jl"))
        steps=joinpath(series,"steps.csv")
        contract["trial"]=Dict("policy"=>"growth","steps"=>Experiment.digest(steps),"target"=>target)
        decisions=energy_rows(joinpath(trial,"growth.csv"))
        stages=energy_rows(joinpath(trial,"lines.csv"))
        @assert length(decisions)==length(records) && length(stages)==2length(records)
        for (i,(r,d)) in enumerate(zip(records,decisions))
            a,b=stages[2i-1:2i]
            @assert a.step==b.step==r.step==d.step
            @assert (a.stage,b.stage)==("midpoint","endpoint")
            @assert max(parse(Int,a.newton),parse(Int,b.newton))==parse(Int,d.it)
            @assert maximum(parse.(Float64,(a.thermal,b.thermal,a.relative,b.relative)))==parse(Float64,r.balance)
        end
        # Only the proposed duration can differ at the first endpoint.
        ref=native_trial(series,start,base)
        firststep=native_trial(trial,start,contract)
        x=copy(firststep.st)
        x.dt_next=ref.st.dt_next
        @assert isequal(x,ref.st)
        @assert all(isequal(ref.data[key],firststep.data[key]) for key in
                    ("h","χ","q","bath","angular_sha256"))
        @assert firststep.st.dt_next==firststep.st.dt*parse(Float64,first(decisions).factor)
    elseif mode==:iterate
        contract=method_contract(base,("cloud_stream_lw_trial.jl","cloud_gas_rows.jl",
                                        "stream_lw_block.jl","stream_lw_response.jl"))
        contract["trial"]=Dict("iterate"=>true)
        @assert start<=target && length(records)==1
        checks=energy_rows(joinpath(trial,"verification.csv"))
        @assert Set(parse(Float64,r.theta) for r in checks)==Set((0.5,1.0))
        material=0
        for solve in unique(r.solve for r in checks)
            group=filter(r->r.solve==solve,checks)
            @assert last(group).status=="resolved"
            work=parse(Int,first(group).before)+sum(parse(Int,r.after) for r in group)
            @assert work<=cfg.solver.newton_max_iter
            material+=work
        end
        @assert material==parse(Int,only(records).niters)
    else
        error("Expected growth or iterate")
    end
    a=inspect_path(out,start,:original,series,base,seed,geo,target-start+1)
    b=inspect_path(out,start,mode,trial,contract,seed,geo,length(records))
    matched(out,start,:original,a,mode,b)
    for (name,state) in ((:original,a.state),(mode,b.state))
        check_lw(out,state.st.step,name,state.st,cfg,bc)
    end
    verify_cloud_inputs(root,pin,0,23)
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    length(ARGS)==9 || error("Expected TABLES RUN PIN SCHEDULE SERIES TRIAL OUT MODE TARGET")
    window(ARGS[1:7]...,Symbol(ARGS[8]),parse(Int,ARGS[9]))
end
