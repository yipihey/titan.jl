"""Time-integrated transmission for rays that traverse the whole sphere in one interval."""
module IRFluence
import ..Characteristics as CT

struct CompleteCrossing end

# A face timeline consists of an initial signal from the old material
# followed by steady illumination from the boundary. The latter starts
# after a flight of length D from that boundary. For h larger than the
# full chord, every part of the initial signal traverses every remaining
# segment in this interval. Its flight through the next segment is a
# constant L, independent of its arrival time. Attenuation, integrated
# gain and storage on this part of the edge are affine in intensity.
# Preserve its fluence. Keep the steady tail separate because its last
# L contributes to the terminal spatial profile of the next segment.
function CT.rectangle!(top,right,old,left,L,h,χ,q,bath,::CompleteCrossing)
    length(left)<=2 && iszero(last(left).half) ||
        error("Expected steady incident tail")
    if length(left)==2
        first(left).stop < CT.time_sum(h,-L) || error("Incomplete chord crossing")
    end
    moments=CT.rectangle!(top,right,old,left,L,h,χ,q,bath,Val(:moment))
    if length(right)>2
        point=CT.origin
        integral=zero(q)
        for i in 1:length(right)-1
            p=right[i]
            integral+=CT.span(p.stop,point)*p.mean
            point=p.stop
        end
        mean=integral/CT.span(point,CT.origin)
        right[1]=CT.Piece(point,mean,zero(mean))
        right[2]=last(right)
        resize!(right,2)
    end
    moments
end

function advance!(out,old,geo,χ,q,h,bath;kwargs...)
    # Strictly longer than a diameter guarantees a nonempty steady tail
    # on every annulus. The ordinary solver handles grazing time cuts,
    # subdivided incident histories and all shorter intervals.
    if h>2last(geo.r) && isinf(out.spacing)
        return CT.advance!(out,old,geo.disk,χ,q,h,bath;projection=CompleteCrossing(),kwargs...)
    end
    CT.advance!(out,old,geo.disk,χ,q,h,bath;projection=Val(:moment),kwargs...)
end
end
