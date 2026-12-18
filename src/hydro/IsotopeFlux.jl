# Nonuniform-grid analogue of the harmonic van Leer reconstruction.
# Source cell k, downstream neighbour d, upstream neighbour u.
@inline function graded_face(q,r,rc,v,j,n)
    direction = value(v)>=0 ? 1 : -1
    k = direction==1 ? j-1 : j
    (k==1 || k==n) && return q[k]
    d,u = k+direction,k-direction
    upstream = (q[k]-q[u])/(rc[k]-rc[u])
    downstream = (q[d]-q[k])/(rc[d]-rc[k])
    a,b = value(upstream),value(downstream)
    ((a>0 && b>0) || (a<0 && b<0)) || return q[k]
    # Multiply both weights by a common scale by taking the ratio
    # of the smaller to the larger. Avoid forming a product of slopes.
    left = r[j]-rc[k]
    right = rc[d]-r[j]
    if abs(a)<=abs(b)
        x,y = left*(upstream/downstream),right
    else
        x,y = left,right*(downstream/upstream)
    end
    # Both have the same sign. Evaluate from the nearer endpoint in
    # abundance to retain a small complement when x/(x+y) rounds to 1.
    delta = q[d]-q[k]
    abs(value(x))<=abs(value(y)) ? q[k]+delta*(x/(x+y)) : q[d]-delta*(y/(x+y))
end

"""
Reconstruct the nuclear species together on interior faces j = 2:n.
Each scalar uses a bounded interpolation between adjacent cell means.
Scale only the larger of the two total mass changes (gains and losses)
so the face preserves the donor's sum of AᵢYᵢ, including any prior drift.
For equal spacing the scalar interpolation is the harmonic van Leer
formula. For linear data the weight is the fractional distance to the
face. Do not renormalize cells or create mass at depleted interfaces.
"""
function balanced_faces!(face,Y,r,rc,u,n)
    size(Y)==size(face)==(length(NUC_AA),n) && length(rc)==n &&
        length(r)==length(u)==n+1 || throw(DimensionMismatch("Nuclear transport stencil"))
    @inbounds for j in 2:n
        k = value(u[j])>=0 ? j-1 : j
        gain = loss = zero(eltype(face))
        for i in eachindex(NUC_AA)
            f = graded_face(view(Y,i,:),r,rc,u[j],j,n)
            face[i,j] = f
            change = NUC_AA[i]*(f-Y[i,k])
            if value(change)>0
                gain += change
            elseif value(change)<0
                loss -= change
            end
        end
        # Both sums vanish for uniform data or a donor at an extremum
        # in every isotope. Choose the donor derivative in that case.
        if value(gain)==0 || value(loss)==0
            for i in eachindex(NUC_AA)
                face[i,j] = Y[i,k]
            end
            continue
        end
        shrink_gains = value(gain)>value(loss)
        big,small = shrink_gains ? (gain,loss) : (loss,gain)
        # Use a convex combination evaluated from the nearer end.
        # In particular, preserve small abundances when small ≈ big.
        w = small/big
        complement = (big-small)/big
        for i in eachindex(NUC_AA)
            delta = face[i,j]-Y[i,k]
            if shrink_gains ? value(delta)>0 : value(delta)<0
                face[i,j] = value(w)<0.5 ? Y[i,k]+w*delta : face[i,j]-complement*delta
            end
        end
    end
    face
end
