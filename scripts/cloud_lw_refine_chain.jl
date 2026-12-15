# Local refinement of the final interval of a conditional LW trajectory.
# Verify the unmodified anchor and require an exactly divisible clock.
using SHA
abspath(PROGRAM_FILE)==(@__FILE__) || error("Use an isolated process")
length(ARGS)==10 || error("Expected TABLES RUN PIN SCHEDULE PARENT OUT FIRST TARGET STEPS.csv DIVISOR")
const subdivisions=parse(Int,pop!(ARGS))
@assert subdivisions>1 && parse(Int,ARGS[7])>74
const substep=Ref(NaN)

function limit_interval!(st,contract)
    start=_clock(st)
    left=refinement_cap(start,goal,st.dt_next,0.,false)
    duration=left/subdivisions
    @assert 0<duration<=st.dt_next && left<=st.dt_next
    cursor=start
    for _ in 1:subdivisions
        next=Titan.State.clock_after(cursor...,duration)
        @assert cursor<next<=goal
        cursor=next
    end
    @assert cursor==goal
    substep[]=duration
    contract["methods"][basename(@__FILE__)]=Experiment.digest(@__FILE__)
    contract["trial"]["subdivisions"]=subdivisions
end

# Same guarded solver, alternating passes, source, and failure diagnostics.
# Add the comparison limit only after checking the original parent contract.
chain=joinpath(@__DIR__,"cloud_lw_chain.jl")
code=read(chain,String)
@assert bytes2hex(sha256(code))=="e79525bae5df6b80a42abb9135f3c200fa4a0155719d2db1ffa00ccc4fccd811"
load_parent="saved=read_stream(path,cfg,initial,contract)"
cap="cap=refinement_cap(_clock(st),goal,st.dt_next,cfg.solver.dt_min,true)"
@assert count(load_parent,code)==count(cap,code)==1
Base.include_string(Main,replace(code,
    "abspath(PROGRAM_FILE)==(@__FILE__) || error(\"Use an isolated process\")"=>"",
    load_parent=>load_parent*"\n    limit_interval!(saved[1],contract)",
    cap=>"cap=min(substep[],"*chopprefix(cap,"cap=")*")"),chain)
