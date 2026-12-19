"""Physical step proposals for the experimental moving cloud."""
module IonClock
import ..ReactingDynamics as Dyn
using Titan.State: remaining_time, step_clock

const initial=(time=0.,time_lo=0.,rate=0.)

# The mechanical energy rate in units of P V, with no cancellation of
# expansion and dissipation. Evaluate the same stress as the momentum
# equation at the old state, without extrapolating the grid.
function mechanical_rate(model,state)
    peak=0.
    zone=0
    for (k,s) in enumerate(state.gas)
        l,r=state.u[k],state.u[k+1]
        x=Dyn.deformation(model,state,k,l,r,0.)
        volume=model.mass[k]/s.rho
        rate=(abs(x.right*r-x.left*l)+(x.lo*l-x.hi*r)/s.pressure)/volume
        isfinite(rate) && rate>=0 || error("Invalid mechanical rate in shell $k")
        if rate>peak
            peak,zone=rate,k
        end
    end
    (;peak,zone)
end

# Compare work with initial thermal pressure times volume. Use the
# actual finite-volume work, including motion too small to register in
# the rounded radii. A separate log change catches a fast thermal or
# chemical response, including nearly isochoric heating.
function changes(model,old,state,dt)
    peak=0.
    zone=0
    kind=:steady
    for (k,s) in enumerate(old.gas)
        t=state.gas[k]
        x=Dyn.deformation(model,old,k,state.u[k],state.u[k+1],dt)
        work=(abs(x.dv)*((s.pressure+t.pressure)/2)+x.heat/model.mass[k])/(s.pressure/s.rho)
        for (id,value) in ((:work,work),(:density,abs(log(t.rho/s.rho))),
                           (:pressure,abs(log(t.pressure/s.pressure))),(:temperature,abs(log(t.T/s.T))))
            isfinite(value) && value>=0 || error("Invalid $id change in shell $k")
            if value>peak
                peak,zone,kind=value,k,id
            end
        end
    end
    (;peak,zone,kind)
end

function propose(clock,rate,limit,target)
    0<limit<1 && isfinite(target) && 0<=rate<Inf || throw(ArgumentError("Invalid trial controls"))
    remaining=remaining_time(clock.time,clock.time_lo,target)
    remaining>0 || throw(ArgumentError("Target must advance time"))
    # Aim halfway in log space between a full budget and its bisection.
    # This gives headroom for an increasing rate without quantizing dt.
    fastest=max(rate,clock.rate)
    min(remaining,limit/sqrt(2.)/fastest)
end

function advance(clock,dt,target,change)
    0<dt<=remaining_time(clock.time,clock.time_lo,target) || throw(ArgumentError("Invalid duration"))
    time,time_lo=step_clock(clock.time,clock.time_lo,dt,target)
    (clock.time,clock.time_lo)<(time,time_lo)<=(target,0.) || error("Unresolved clock advance")
    rate=change/dt
    0<=rate<Inf || error("Invalid change rate")
    (;time,time_lo,rate)
end
end
