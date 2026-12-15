"""Reuse the transport coefficients on parallel strips of the same length."""
module IRFlight
import ..Characteristics as CT

struct Cache end

struct Flight{T}
    t::Float64
    transmission::T
    path::T
    emitted::T
    stored::T
end

# A rectangle has at most one positive width family with constant
# travel. If h>L these rays traverse the segment in L. If h<L they
# stay in it for the whole step h. All other flights have varying
# length and use the usual analytic integrals and slope projection.
function CT.rectangle!(top,right,old,left,L,h,χ,q,bath,::Cache)
    # Only two or more strips in the constant-flight part can reuse
    # coefficients. A cut through the first (last) strip can leave
    # arbitrarily many pieces on the other, variable-flight side.
    multiple=h>L ? first(left).stop<CT.time_sum(h,-L) :
                   length(old)>1 && old[end-1].stop>(h,0.)
    if !multiple
        return CT.rectangle!(top,right,old,left,L,h,χ,q,bath,Val(:moment))
    end
    t=min(h,L)
    x=χ*t
    w,v,_=CT.ray_weights(x)
    path=t*w
    f=Flight(t,exp(-x),path,q*path,q*t*t*v)
    CT.rectangle!(top,right,old,left,L,h,χ,q,bath,f)
end

@inline function CT.propagate(a,b,t,d,χ,q,f::Flight)
    iszero(d) || return CT.propagate(a,b,t,d,χ,q,Val(:moment))
    t==f.t || error("Inconsistent fixed flight time")
    mean=(a+b)*0.5
    (f.transmission*mean+f.emitted,f.transmission*((b-a)*0.5),mean*f.path+f.stored)
end

function advance!(out,old,geo,χ,q,h,bath;kwargs...)
    CT.advance!(out,old,geo.disk,χ,q,h,bath;projection=Cache(),kwargs...)
end
end
