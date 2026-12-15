# Load with -L before cloud_lw_partition.jl. Advance the same one-step
# solver to a two-word reference clock, using no reference state after
# the starting checkpoint. Keep trial bundles in a separate namespace.
using SHA
length(ARGS)==10 || error("Expected TABLES RUN PIN SCHEDULE SERIES OUT FIRST TARGET STEPS.csv reference|restart")
const interval_origin=pop!(ARGS)
@assert interval_origin in ("reference","restart")
const interval_table=pop!(ARGS)
const interval_digest=bytes2hex(sha256(read(interval_table)))
const interval_target=parse(Int,pop!(ARGS))
const interval_first=parse(Int,ARGS[7])
@assert interval_first>=length(readlines(ARGS[4]))
const interval_goal=let row=only(filter(x->startswith(x,"$interval_target,"),readlines(interval_table)))
    Tuple(parse.(Float64,split(row,',')[2:3]))
end

function interval_parent(path,cfg,initial,contract)
    parent=deepcopy(contract)
    mark_lw!(contract)
    for name in ("cloud_refinement.jl",basename(@__FILE__))
        contract["methods"][name]=Experiment.digest(joinpath(@__DIR__,name))
    end
    merge!(contract["trial"],Dict("target"=>interval_target,"steps"=>interval_digest))
    saved=read_stream(path,cfg,initial,interval_origin=="restart" ? contract : parent)
    @assert saved[1].step+1==interval_first && _clock(saved[1])<interval_goal
    saved
end

function run_partition_interval end

function run_cloud(lit,root,pin,schedule,dir::String,capacity,ray_rows,stop,resume_path)
    @assert basename(PROGRAM_FILE)=="cloud_lw_partition.jl"
    @assert stop==interval_first && dir==folder
    # body is the unmodified driver already verified by the trial.
    start=first(findfirst("function run_cloud(",body))
    loop=body[start:last(findnext("\nend\n",body,start))]
    sequence="for step in st.step+1:last_step"
    @assert all(count(s,loop)==1 for s in (resume,sequence,"cap=Inf","r.ok &&"))
    Base.include_string(Main,replace(loop,
        "function run_cloud("=>"function run_partition_interval(",
        resume=>replace(resume,"read_stream("=>"interval_parent("),
        sequence=>"while _clock(st)<interval_goal\n        step=st.step+1",
        "cap=Inf"=>"cap=refinement_cap(_clock(st),interval_goal,st.dt_next,cfg.solver.dt_min,true)",
        "r.ok &&"=>"_clock(before)<_clock(st)<=interval_goal && r.ok &&"),driver)
    Base.invokelatest(run_partition_interval,lit,root,pin,schedule,dir,capacity,ray_rows,stop,resume_path)
    @assert Experiment.digest(interval_table)==interval_digest
end
