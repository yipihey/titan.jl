# Consecutive adaptive steps with the fixed-material BDF estimate.
# Use a reference endpoint only for timing. Never import its solution.
using SHA
abspath(PROGRAM_FILE)==(@__FILE__) || error("Use an isolated process")
length(ARGS)==10 || error("Expected TABLES RUN PIN SCHEDULE PARENT OUT FIRST TARGET STEPS.csv reference|restart")
const origin=pop!(ARGS)
@assert origin in ("reference","restart")
const clock_file=pop!(ARGS)
const clock_hash=bytes2hex(sha256(read(clock_file)))
const target_step=parse(Int,pop!(ARGS))
const begin_step=parse(Int,ARGS[7])
@assert begin_step>=length(readlines(ARGS[4]))
const goal=let row=only(filter(r->startswith(r,"$target_step,"),readlines(clock_file)))
    Tuple(parse.(Float64,split(row,',')[2:3]))
end

# Use exactly the installation code of the fixed-duration test.
# Refuse source changes that could silently select a different method.
loader=joinpath(@__DIR__,"cloud_lw_endpoint_refine.jl")
setup=read(loader,String)
@assert bytes2hex(sha256(setup))=="3691a3a4124e54dd49036161201d630c2b6847480ef1e605d86f95e237943f17"
load_start=first(findfirst("# Load the pinned",setup))
load_end=prevind(setup,first(findfirst("function interval(",setup)))
Base.include_string(Main,setup[load_start:load_end],loader)

function adaptive_contract!(contract)
    mark_lw!(contract)
    for name in ("cloud_lw_endpoint_refine.jl","cloud_refinement.jl",basename(@__FILE__))
        contract["methods"][name]=Experiment.digest(joinpath(@__DIR__,name))
    end
    merge!(contract["trial"],Dict("target"=>target_step,"steps"=>clock_hash))
end

function adaptive_parent(path,cfg,initial,contract)
    origin=="restart" && adaptive_contract!(contract)
    saved=read_stream(path,cfg,initial,contract)
    @assert saved[1].step+1==begin_step && _clock(saved[1])<goal
    origin=="reference" && adaptive_contract!(contract)
    saved
end

# Retain the original adaptive controller and its retry handling. As
# in the isolated test a failed joint solve stops before publication.
start=first(findfirst("function run_cloud(",body))
loop=body[start:last(findnext("\nend\n",body,start))]
sequence="for step in st.step+1:last_step"
@assert all(count(s,loop)==1 for s in (resume,sequence,"cap=Inf","r.ok &&"))
Base.include_string(Main,replace(loop,
    resume=>replace(resume,"read_stream("=>"adaptive_parent("),
    sequence=>"while _clock(st)<goal\n        step=st.step+1",
    "cap=Inf"=>"cap=refinement_cap(_clock(st),goal,st.dt_next,cfg.solver.dt_min,true)",
    "r.ok &&"=>"_clock(before)<_clock(st)<=goal && r.ok &&"),driver)
Base.invokelatest(run_cloud,ARGS[1:4]...,folder,128,true,begin_step,
                  joinpath(ARGS[5],"checkpoint-$(begin_step-1)"))
@assert Experiment.digest(clock_file)==clock_hash
