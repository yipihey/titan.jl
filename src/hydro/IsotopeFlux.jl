function _balanced_faces_range!(face, Y, r, rc, u, n::Int, j1::Int, j2::Int)
    @inbounds for j in j1:j2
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
    return face
end

function _balanced_faces_pfor!(face, Y, r, rc, u, n::Int, nw::Int)
    nf = n - 1
    titan_pfor(nw) do w
        j1 = 1 + ((w - 1) * nf) ÷ nw + 1
        j2 = 1 + (w * nf) ÷ nw
        j1 <= j2 && _balanced_faces_range!(face, Y, r, rc, u, n, j1, j2)
    end
    return face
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
    n < 2 && return face
    T = eltype(face)
    nw = (Threads.nthreads() > 1 && (T <: ForwardDiff.Dual ? n >= 64 : n >= 128)) ?
         min(Threads.nthreads(), cld(n - 1, 16)) : 1
    return nw > 1 ? _balanced_faces_pfor!(face, Y, r, rc, u, n, nw) :
                    _balanced_faces_range!(face, Y, r, rc, u, n, 2, n)
end

# Use the same transport operator for the full residual and for the
# isotope-only Newton correction. Copy the balanced faces for species i
# before the residual overwrites their storage. The three work vectors
# are private to the caller and can also carry ForwardDiff dual numbers.
@inline function _isotope_row!(cell, face, mix, Y, i, balanced, ws, bc, n, lagrangian, mixing)
    T = eltype(face)
    @inbounds begin
        for k in 1:n
            cell[k] = Y[i,k]
        end
        face[1] = cell[1]
        mix[1] = zero(T)
        for j in 2:n
            face[j] = if balanced !== nothing
                balanced[i,j]
            elseif lagrangian
                zero(T)
            else
                graded_face(cell,ws.rθ,ws.rcθ,ws.ur[j],j,n)
            end
            mix[j] = mixing ? -ws.C_mix[j] * (cell[j]-cell[j-1]) : zero(T)
        end
        inflow = bc.outer_kind == :inflow && value(ws.ur[n+1]) < 0 &&
                 bc.Y_outer !== nothing && i <= length(bc.Y_outer)
        face[n+1] = inflow ? bc.Y_outer[i] : cell[n]
        mix[n+1] = zero(T)
    end
    nothing
end
