# Load before cloud_stream_observe.jl with -L. Profile only the new leg.
# Replaying the exact parent warms the solver in this same process.
using Profile

function run_cloud(lit,root,pin,schedule,dir::String,capacity,ray_rows,stop,resume)
    basename(PROGRAM_FILE)=="cloud_stream_observe.jl" || error("Use the stage recorder")
    advance()=invoke(run_cloud,NTuple{9,Any},lit,root,pin,schedule,dir,capacity,ray_rows,stop,resume)
    stop==parse(Int,ARGS[7]) && return advance()
    dir==ARGS[6] && stop==parse(Int,ARGS[8]) || error("Unexpected profiling range")
    # Same 10 ms sampling period as profile_cloud_steps.jl. A fixed buffer
    # bounds the overhead. Use short legs and inspect the sample count.
    Profile.init(n=4_000_000,delay=0.01)
    Profile.clear()
    @profile begin
        timing=@timed advance()
    end
    s=runtime[]
    Experiment.append_row(joinpath(dir,"profile.csv"),
        (;first=parse(Int,ARGS[7])+1,last=stop,wall_s=timing.time,compile_s=timing.compile_time,
          gc_s=timing.gctime,allocated_bytes=timing.bytes,rss=Sys.maxrss(),
          transport_bytes=Base.summarysize(s),scratch_bytes=Base.summarysize(s.scratch)))
    for format in (:flat,:tree)
        open(joinpath(dir,"$format.txt"),"w") do io
            Profile.print(IOContext(io,:displaysize=>(24,300));format,sortedby=:count,C=false)
        end
    end
    timing.value
end
