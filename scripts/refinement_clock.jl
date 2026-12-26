# A scheduled output is a single Float64. A free checkpoint carries the
# low part as well. Never snap a refined free step to a rounded output.
refinement_clock(st) = (st.time,hasproperty(st,:time_lo) ? st.time_lo : 0.0)

function refinement_cap(start,goal,proposal,dt_min)
    high,low = Titan.State.time_sum(goal[1],-start[1])
    left = high + (low + (goal[2]-start[2]))
    left >= dt_min || error("Refinement interval below solver minimum")
    # A difference between compensated clocks may need two durations.
    # Bisect instead of leaving an unresolvable remainder after a retry.
    stop = Titan.State.clock_after(start...,min(proposal,left))
    if stop != goal && (proposal >= left || Titan.State.clock_after(stop...,dt_min) > goal)
        dt_min <= left/2 <= proposal || error("Cannot split interval above solver minimum")
        return left/2
    end
    left
end
