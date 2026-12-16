# Interpolate a thermalized radiation group along its Planck curve.
# Keep the stored endpoint energies, including departures from equilibrium.
using Titan.MultigroupRad: planck_group_fracs!
using ForwardDiff: value

function planck_weights(t0::Float64,t1,edges)
    n=length(edges)+1
    half=one(t1)/2
    tm=(t0+t1)*0.5
    a,b,c=Vector{Float64}(undef,n),Vector{typeof(t1)}(undef,n),Vector{typeof(t1)}(undef,n)
    planck_group_fracs!(a,t0,n,edges)
    planck_group_fracs!(b,tm,n,edges)
    planck_group_fracs!(c,t1,n,edges)
    # The common radiation constant divides out. Group 1 already has
    # a time-resolved angular history and retains the original weights.
    b[1]=half
    for g in 2:n
        x=a[g]*t0^4
        y=b[g]*tm^4
        z=c[g]*t1^4
        # At relative contrasts below sqrt(eps), the curvature of a
        # smooth thermal trajectory is at roundoff. Avoid a 0/0 secant.
        scale=max(x,value(z))
        if abs(value(z)-x)<=sqrt(eps(Float64))*scale
            b[g]=half
        else
            w=(y-x)/(z-x)
            0<=value(w)<=1 || error("Nonmonotone band integral")
            b[g]=w
        end
    end
    b
end
