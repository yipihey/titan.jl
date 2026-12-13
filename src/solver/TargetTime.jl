# Two rounded half steps can leave exactly one clock tick before an
# output time. Taking that last tick resets the controller to a step of
# order eps(t). Split the remaining interval instead, only when both
# pieces fit above dt_min. Never increase a proposal or any hard cap.
function target_cap(t,target,proposal,dt_min,limit=Inf)
    cap = min(target-t,limit)
    endpoint = t + min(proposal,cap)
    if isfinite(target) && t < endpoint < target && nextfloat(endpoint) == target
        mid = t + (target-t)/2
        if dt_min <= mid-t <= min(proposal,cap) && target-mid >= dt_min
            return mid-t
        end
    end
    cap
end
