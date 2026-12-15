# Compare subdivision levels from a single native reference checkpoint.
# Require exact clocks and recompute the group 3 fluxes from each state.
include("check_stream_lw_path.jl")

function verify_series(lit,root,pin,schedule,series,out,start,paths;predictor=:endpoint)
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
        contract=lw_trial_contract(base,path,cfg,predictor)
        if n>1 || predictor==:partition
            launcher=predictor==:partition ? "partition_refinement.jl" : "cloud_lw_endpoint_refine.jl"
            contract=method_contract(contract,(launcher,))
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

# Compare an adaptive interval to the same elapsed time in the reference.
# The standalone full-step trial is independently produced. Its state and
# radiation history must be reproduced before comparing the longer leg.
function verify_adaptive(lit,root,pin,schedule,series,out,start,target,full,leg,replay=nothing;
                         predictor=:endpoint)
    verify_cloud_inputs(root,pin,0,23)
    base=stream_contract(root,pin,schedule,128,true)
    _,cfg,bc=Experiment.restore(root;exact_runtime=true)
    replay_tables(lit,cfg)
    seed=native_trial(series,start-1,base)
    geo=Rays.geometry(seed.st.r)
    @assert predictor in (:endpoint,:partition)
    control=lw_trial_contract(base,full,cfg,predictor)
    methods=predictor==:partition ? ("cloud_refinement.jl","partition_interval.jl") :
          ("cloud_lw_endpoint_refine.jl","cloud_refinement.jl","cloud_lw_adaptive.jl")
    trial=method_contract(lw_trial_contract(base,leg,cfg,predictor),methods)
    merge!(trial["trial"],Dict("target"=>target,
           "steps"=>Experiment.digest(joinpath(series,"steps.csv"))))
    a=native_trial(full,start,control)
    b=native_trial(leg,start,trial)
    @assert isequal(a.st,b.st) && a.cfg==b.cfg
    for key in ("step","h","χ","q","bath","angular_sha256")
        @assert isequal(a.data[key],b.data[key])
    end
    @assert only(energy_rows(joinpath(full,"steps.csv")))==first(energy_rows(joinpath(leg,"steps.csv")))
    @assert isequal(h5open(read,joinpath(full,"step-$start.h5")),
                    h5open(read,joinpath(leg,"step-$start.h5")))
    mkdir(out)
    original=inspect_path(out,start,:original,series,base,seed,geo,target-start+1)
    result=inspect_leg(out,leg,trial,seed,geo,:adaptive,cfg,bc)
    matched(out,start,:original,original,:adaptive,result)
    # Distinguish steps limited by the comparison clock from controller
    # decisions. Compute the remaining time independently at high precision.
    clock(st)=(st.time,st.time_lo)
    goal=clock(original.state.st)
    t,proposal=clock(seed.st),seed.st.dt_next
    for row in energy_rows(joinpath(out,"centres.csv"))
        left=Float64((BigFloat(goal[1])-t[1])+(BigFloat(goal[2])-t[2]))
        dt=parse(Float64,row.dt)
        exact=Titan.State.clock_after(t...,left)==goal
        requested=min(proposal,left)
        next=Titan.State.clock_after(t...,requested)
        split=next!=goal && (proposal>=left ||
              Titan.State.clock_after(next...,cfg.solver.dt_min)>goal)
        limit=split ? left/2 : requested
        @assert 0<dt<=limit && (parse(Int,row.retries)>0 || dt==limit)
        Experiment.append_row(joinpath(out,"timing.csv"),
            (;step=parse(Int,row.step),proposal,left,exact,split,limit,dt))
        t=Titan.State.clock_after(t...,dt)
        proposal=parse(Float64,row.dt_next)
    end
    @assert t==goal
    check_lw(out,target,:original,original.state.st,cfg,bc)
    if !isnothing(replay)
        # The new process may have an empty line cache. Compare physics
        # and solver decisions, excluding cache counts and timings.
        records=energy_rows(joinpath(leg,"steps.csv"))
        rows=energy_rows(joinpath(replay,"steps.csv"))
        @assert 0<length(rows)<length(records)
        @assert rows==last(records,length(rows))
        k=parse(Int,first(rows).step)
        parent=native_trial(leg,k-1,trial)
        repeat=mkdir(joinpath(out,"restart"))
        inspect_leg(repeat,replay,trial,parent,geo,:restart,cfg,bc)
        for row in rows
            step=parse(Int,row.step)
            compare_material(native_trial(leg,step,trial),native_trial(replay,step,trial))
            file="step-$step.h5"
            @assert isequal(h5open(read,joinpath(leg,file)),h5open(read,joinpath(replay,file)))
        end
    end
    verify_cloud_inputs(root,pin,0,23)
end

if !isempty(ARGS) && first(ARGS) in ("--adaptive","--partition")
    predictor=popfirst!(ARGS)=="--partition" ? :partition : :endpoint
    length(ARGS) in (10,11) || error("Expected TABLES RUN PIN SCHEDULE REFERENCE OUT FIRST TARGET FULL LEG [REPLAY]")
    verify_adaptive(ARGS[1:6]...,parse(Int,ARGS[7]),parse(Int,ARGS[8]),ARGS[9:end]...;predictor)
else
    partition=!isempty(ARGS) && first(ARGS)=="--partition-refine"
    partition && popfirst!(ARGS)
    length(ARGS) in (9,10) || error("Expected TABLES RUN PIN SCHEDULE REFERENCE OUT FIRST FULL HALF [QUARTER]")
    verify_series(ARGS[1:6]...,parse(Int,ARGS[7]),ARGS[8:end];predictor=partition ? :partition : :endpoint)
end
