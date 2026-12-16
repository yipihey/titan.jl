"""Storage bound for an ordinary moment sweep of the fixed cloud grid."""
module IRPieceStorage
import ..Characteristics as CT

# One incident strip per chord. In one directed segment only one
# incoming edge can split a strip (h < L or h > L, never both).
# The final outgoing timeline contains at least one strip, cancelling
# the incident one. Sum across segments and chords. This bound does
# not apply to Layer subdivision or a time-resolved external source.
function reserve!(out::CT.Field,old::CT.Field)
    out.grid===old.grid && out.spacing==old.spacing==Inf && out.pieces!==old.pieces ||
        throw(ArgumentError("Expected distinct fields on the same unsubdivided grid"))
    n=length(old.pieces)+length(old.ends)
    sizehint!(out.pieces,n;shrink=false)
    n
end

function advance!(out,old,g,chi,q,h,bath;pressure=nothing,projection=Val(:moment))
    n=reserve!(out,old)
    invoke(CT.advance!,Tuple{CT.Field,CT.Field,Any,Any,Any,Float64,Any},
           out,old,g,chi,q,h,bath;pressure,projection)
    length(out.pieces)<=n || error("Unexpected angular subdivision")
    out
end
end
