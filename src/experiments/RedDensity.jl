# Initial gas reconstruction only. Panel A sets the density shape and
# panel B fixes enclosed masses. A common number-to-mass conversion
# cancels in the density ratios.
function _red_anchors(curves)
    tm,t = curves["T_M"]
    vm,v = curves["vr_M"]
    cold = tm[argmin(t)]
    # Use the first sample in a tied trough, as for the other extrema.
    inner = findfirst(i -> 1 < i < length(v) && v[i-1] > v[i] <= v[i+1],eachindex(v))
    isnothing(inner) && throw(ArgumentError("Missing inner infall minimum"))
    (vm[inner], cold, vm[argmin(v)], tm[argmax(t)])
end

# Integral of 4πr²ρ for a power law. In log radius the integrand is
# exponential. expm1 handles slopes arbitrarily close to -3.
function _red_shell(r0,r1,ρ0,Δlogρ)
    width = log(r1/r0)
    x = 3width + Δlogρ
    return 4π*r0^3*ρ0*width*(iszero(x) ? 1.0 : expm1(x)/x)
end

"""Continuous density, integrated from the flat plateau to the gas edge."""
function _red_density(curves,R_pc,M_core)
    nr,n = curves["n_r"]
    mr,m = curves["M_r"]
    anchors = _red_anchors(curves)
    edge = log10(R_pc)
    edge <= last(nr) && _lininterp(mr,m,edge) > last(anchors) ||
        throw(ArgumentError("Red density fit needs gas beyond the temperature peak and within panel A"))
    knots = [nr[2]]
    radius = [10.0^knots[1]*PC_CM]
    rho = [M_core / (4π/3 * radius[1]^3)]
    mass = [M_core]
    powers = Float64[]
    for stop in (map(a -> _lininterp(m,mr,a), anchors)...,edge)
        start = last(knots)
        start < stop || throw(ArgumentError("Unordered red landmarks"))
        append!(knots,filter(x -> start < x < stop,nr))
        push!(knots,stop)
        first = length(radius)
        append!(radius,[10.0^x*PC_CM for x in knots[first+1:end]])
        # Match the actual face, including any last-bit round trip in log10.
        stop == edge && (radius[end] = R_pc*PC_CM)
        shape = log(10.0) .* [_lininterp(nr,n,x) for x in knots[first:end]]
        shape .-= shape[1]
        all(<=(0),diff(shape)) || throw(ArgumentError("Nonmonotone panel A"))
        target = 10.0^_lininterp(mr,m,stop)*M_SUN
        # For a positive power p, ρ = ρ_start (n/n_start)^p.
        # Enclosed mass decreases monotonically with p. Bracket it from
        # uniform density (p=0) and the unmodified slopes (p=1).
        function integrate(p,save=false)
            total = mass[first]
            for i in 1:length(shape)-1
                j = first+i
                lo = rho[first]*exp(p*shape[i])
                total += _red_shell(radius[j-1],radius[j],lo,p*(shape[i+1]-shape[i]))
                if save
                    push!(rho,rho[first]*exp(p*shape[i+1]))
                    push!(mass,total)
                end
            end
            total
        end
        lo,hi = 0.0,1.0
        integrate(lo) > target || throw(ArgumentError("No decreasing density fits red mass"))
        while integrate(hi) > target
            hi *= 2
            isfinite(hi) && exp(hi*last(shape)) > 0 || throw(ArgumentError("Unresolved red density"))
        end
        while nextfloat(lo) < hi
            p = (lo+hi)/2
            if integrate(p) > target
                lo = p
            else
                hi = p
            end
        end
        integrate(hi,true)
        push!(powers,hi)
    end
    (;radius,rho,mass,powers)
end

function _red_mass(profile,r)
    i = searchsortedlast(profile.radius,r)
    r == profile.radius[i] && return profile.mass[i]
    r0 = profile.radius[i]
    slope = log(profile.rho[i+1]/profile.rho[i])/log(profile.radius[i+1]/r0)
    profile.mass[i] + _red_shell(r0,r,profile.rho[i],slope*log(r/r0))
end
