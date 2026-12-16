# Paired complete H2 feedback steps. Timing excludes I/O, construction of
# the initial cloud, and garbage collection between pairs. Never continue
# any trajectory from these timed trials.
include("ion_clock_feedback.jl")

function run_pair(case,cfg,data,enabled)
    builds=corrections=retries=0
    function record(x)
        builds+=!x.reused
        corrections+=1
        retries+=x.retry
    end
    solve(base,old,dt;kwargs...)=Moving.step(base,old,dt;kwargs...,reuse_tangent=enabled,linear_observer=record)
    coupled=coupled_step(solve,case,cfg,data)
    (;coupled,builds,corrections,retries)
end

function timed_pair(case,cfg,data,expected,name,out,timing)
    seen=nothing
    for first_held in (false,true)
        GC.gc()
        first=@timed run_pair(case,cfg,data,first_held)
        second=@timed run_pair(case,cfg,data,!first_held)
        plain,held=first_held ? (second,first) : (first,second)
        x=plain.value
        y=held.value
        @assert x.builds==x.corrections && x.retries==0
        @assert x.coupled.result.state==expected.state && x.coupled.power==expected.held
        diagnostics=differences(case,x.coupled,y.coupled)
        stats=(;name,case.dt,x.corrections,x.builds,held_corrections=y.corrections,
            held_builds=y.builds,y.retries,diagnostics...)
        isnothing(seen) ? Experiment.append_row(out,stats) : (@assert seen==stats)
        seen=stats
        Experiment.append_row(timing,(;name,first_held,seconds=plain.time,held_seconds=held.time,
            bytes=plain.bytes,held_bytes=held.bytes,compile=plain.compile_time,held_compile=held.compile_time))
    end
end

function perf(source,boundary,tables,control,flash,out,timing)
    (ispath(out)||ispath(timing)) && error("Choose new files")
    model,initial,cfg,data=clock_seed(source,boundary,tables,260)
    base=merge(model,(linepower=zeros(length(initial.gas)),))
    first=joinpath(control,"step-1/checkpoint")
    contract=TOML.parsefile(joinpath(first,"latest.toml"))["contract"]
    @assert contract["inputs"]==[Experiment.digest(joinpath(source,"checkpoint-260/stream.h5"))]
    point=IonCheckpoint.read_checkpoint(first,contract)
    case=(;base,old=initial,point.dt)
    for enabled in (false,true)
        run_pair(case,cfg,data,enabled)
    end
    timed_pair(case,cfg,data,point,:dark,out,timing)
    path=joinpath(flash,"step-1/checkpoint")
    metadata=TOML.parsefile(joinpath(path,"latest.toml"))["contract"]
    @assert !metadata["reuse_tangent"] && metadata["inputs"]==contract["inputs"]
    bright=IonCheckpoint.read_checkpoint(path,metadata)
    @assert bright.dt==point.dt && metadata["flash"]["exposure"]==0.1
    E=copy(initial.E)
    E[3,:].+=metadata["flash"]["added"]
    lit=merge(case,(old=merge(initial,(;E)),))
    timed_pair(lit,cfg,data,bright,:bright,out,timing)
    # The same three step indices as the earlier first-pass comparison.
    for j in (42,100,123)
        step=problem(control,contract,model,j)
        expected=IonCheckpoint.read_checkpoint(joinpath(control,"step-$j/checkpoint"),contract)
        timed_pair(step,cfg,data,expected,Symbol("step$j"),out,timing)
    end
end

abspath(PROGRAM_FILE)==(@__FILE__) && perf(ARGS...)
