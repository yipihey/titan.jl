# TwoSum recovers the rounding error for either ordering of the inputs.
# Keep the low part separate even in outputs where successive high parts
# can repeat. Never manufacture a positive step with nextfloat.
@inline function time_sum(a::Float64,b::Float64)
    s = a+b
    v = s-a
    s, (a-(s-v)) + (b-v)
end

@inline function clock_after(t,lo,dt)
    hi,err = time_sum(t,dt)
    time_sum(hi,err+lo)
end

@inline function remaining_time(t,lo,target)
    isfinite(target) || return target
    d,e = time_sum(target,-t)
    d + (e-lo)
end

@inline before_target(s,target) = s.time < target || (s.time == target && s.time_lo < 0)

# A requested output has one Float64 value. Its final *duration* must
# also be representable as a Float64. Use the exact output label only
# when the accepted duration is the rounded remaining interval and
# the discrepancy fits its rounding error. Never use eps(epoch) here.
@inline function step_clock(t,lo,dt,target)
    hi,tail = clock_after(t,lo,dt)
    if hi == target && isfinite(hi) && dt == remaining_time(t,lo,target) && abs(tail) <= eps(dt)/2
        return hi,0.0
    end
    return hi,tail
end

# Two rounded half steps can leave exactly one clock tick before an
# output time. Taking that last tick resets the controller to a step of
# order eps(t). Split the remaining interval instead, only when both
# pieces fit above dt_min. Never increase a proposal or any hard cap.
function target_cap(t,target,proposal,dt_min,limit=Inf; lo=0.0)
    left = remaining_time(t,lo,target)
    cap = min(left,limit)
    trial = min(proposal,cap)
    if isfinite(target) && trial < left && left-trial <= max(eps(target),dt_min)
        mid = left/2
        if dt_min <= mid <= trial
            return mid
        end
    end
    cap
end
