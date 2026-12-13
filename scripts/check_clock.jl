"""Replay accepted durations from fully sampled, legacy z19 solver histories.

The reference is the sum of recorded Float64 durations from t=0, including
any final short step used to hit a target. This is an arithmetic audit only.
No state is evolved and no output times are imposed on the new clock.
"""
module ClockAudit
using TOML
include(joinpath(@__DIR__,"..","src","solver","TargetTime.jl"))

function audit(root)
    status = TOML.parsefile(joinpath(root,"status.toml"))
    status["failure_mode"] == "time_resolution" || error("Expected a clock stop")
    t,lo = 0.,0.
    exact = worst = BigFloat(0)
    old = 0.
    repeated = 0
    count = 0
    open(joinpath(root,"solver.csv")) do file
        fields = split(readline(file),',')
        fields[1:3] == ["step","time_s","dt_s"] && !("time_lo_s" in fields) ||
            error("Expected a single-word history")
        for line in eachline(file)
            step,time_s,dt_s = split(line,',')
            count += 1
            dt = parse(Float64,dt_s)
            old += dt
            count == parse(Int,step) && dt > 0 && old == parse(Float64,time_s) ||
                error("History mismatch at step $count")
            next = clock_after(t,lo,dt)
            next > (t,lo) || error("Clock stalled at step $count")
            repeated += next[1] == t
            t,lo = next
            exact += dt
            worst = max(worst,abs((BigFloat(t)+lo)-exact))
        end
    end
    dt = status["attempt_dt_s"]
    old == status["time_s"] && count == status["step"] && old+dt == old ||
        error("Failure record disagrees with history")
    clock_after(old,0.,dt) == (old,dt) || error("Retry duration lost")
    println(join((basename(root),count,old,eps(old),dt,Float64(old-exact),Float64(worst),repeated),','))
end

println("run,steps,old_time_s,spacing_s,failed_dt_s,old_minus_sum_s,max_split_error_s,repeated_high")
foreach(audit,ARGS)
end
