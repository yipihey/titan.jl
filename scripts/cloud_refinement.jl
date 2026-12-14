_clock(s) = (s.time,hasproperty(s,:time_lo) ? s.time_lo : 0.)

# A difference of two two-part clocks need not be one representable
# duration. Halve an inexact final cap instead of crossing the target or
# asking the solver to take a rounding-sized step. Recompute after each
# acceptance, including any controller retry. Never alter an accepted clock.
function refinement_cap(start,goal,proposal,dt_min,free;balanced=false)
    d,e = Titan.State.time_sum(goal[1],-start[1])
    left = d + (e + (goal[2]-start[2]))
    if free
        # Optional comparison schedule. If one proposal would leave a
        # shorter final step, equal halves maximize the shorter duration.
        # Use it only when both halves can reach the exact clock together.
        # A rejected step still returns to the ordinary controller.
        if balanced && dt_min <= left/2 <= proposal < left
            mid = Titan.State.clock_after(start...,left/2)
            if start < mid < goal && Titan.State.clock_after(mid...,left/2)==goal
                return left/2
            end
        end
        # A controller proposal just short of a representable cap can
        # also leave a final interval below dt_min. Test the actual clocks.
        stop = Titan.State.clock_after(start...,min(proposal,left))
        if stop != goal && (proposal >= left || Titan.State.clock_after(stop...,dt_min) > goal)
            dt_min <= left/2 <= proposal || error("Two-part target cannot be split above dt_min")
            return left/2
        end
    end
    left
end

function refinement_energy(before,stage,st,cfg,bc,res)
    if res.mode == :trbdf2
        return check_trbdf2_energy(before,stage,st,cfg,bc,res.dt_used;h2=res.h2)
    end
    res.mode in (:be,:be_fallback) || error("Unknown integration mode")
    isnothing(res.h2.midpoint) || error("Unexpected midpoint for backward Euler")
    θ = cfg.solver.integrator == :be ? cfg.solver.theta_be : 1.0
    Titan.EnergyLedger.check_step_energy(before,st,cfg,bc,res.dt_used,θ;h2=res.h2)
end
