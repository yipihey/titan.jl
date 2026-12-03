"""
Implicit-function-theorem linear solves over `Float64` or (nested) `ForwardDiff.Dual` value types, shared by
the CR atom (`ModelAtom`) and the metal-field lift of `FreeEnergyEOS`.  Moved verbatim from `ModelAtom`; the
routines are generic over any nesting depth of Duals.
"""
module DualIFT

using LinearAlgebra
using ForwardDiff

# ---- IFT solve for value types that are themselves Duals (second-order AD) -------------------------------------------
# Factorisation of a matrix A over V = Float64 or a Dual: `lu!` of the value part (LAPACK at the bottom), plus the partial
# matrices of each level.  Solving A X = R with R over the same Dual type is the implicit-function-theorem layer
# dX = A⁻¹ (dR − dA X) with A's VALUE factorised once and applied recursively, i.e. the same routine at every depth;
# no Dual arithmetic enters the LU.  `nothing` = non-finite or singular value matrix (caller returns NaN, see above).
@inline function _ift_factor(Av::Matrix{Float64})
    all(isfinite, Av) || return nothing
    F = lu!(copy(Av); check = false)
    return issuccess(F) ? F : nothing
end
struct _DualLU{Tag,V,C,FV}
    F::FV
    dA::NTuple{C,Matrix{V}}
end
function _ift_factor(A::Matrix{ForwardDiff.Dual{Tag,V,C}}) where {Tag,V,C}
    m = size(A, 1)
    Av = Matrix{V}(undef, m, m)
    @inbounds for j in 1:m, i in 1:m
        Av[i, j] = ForwardDiff.value(A[i, j])
    end
    F = _ift_factor(Av)
    F === nothing && return nothing
    dA = ntuple(c -> Matrix{V}([ForwardDiff.partials(A[i, j])[c] for i in 1:m, j in 1:m]), Val(C))
    return _DualLU{Tag,V,C,typeof(F)}(F, dA)
end
_ift_solve(F::LU{Float64}, X::Matrix{Float64}) = F \ X
function _ift_solve(F::_DualLU{Tag,V,C}, X::Matrix{ForwardDiff.Dual{Tag,V,C}}) where {Tag,V,C}
    m, k = size(X)
    Xv = Matrix{V}(undef, m, k)
    @inbounds for j in 1:k, i in 1:m
        Xv[i, j] = ForwardDiff.value(X[i, j])
    end
    U = _ift_solve(F.F, Xv)
    Rc = ntuple(Val(C)) do c
        R = Matrix{V}(undef, m, k)
        dAc = F.dA[c]
        @inbounds for q in 1:k, i in 1:m
            sacc = ForwardDiff.partials(X[i, q])[c]
            for j in 1:m
                sacc = sacc - dAc[i, j] * U[j, q]
            end
            R[i, q] = sacc
        end
        _ift_solve(F.F, R)
    end
    out = Matrix{ForwardDiff.Dual{Tag,V,C}}(undef, m, k)
    @inbounds for q in 1:k, i in 1:m
        out[i, q] = ForwardDiff.Dual{Tag}(U[i, q], ForwardDiff.Partials{C,V}(ntuple(c -> Rc[c][i, q], Val(C))))
    end
    return out
end

# Does `x` carry any derivative information (a nonzero partial at any nesting level)?  `_anynz` is "value or partial nonzero".
@inline _anynz(x::Float64) = x != 0.0
@inline _anynz(x::ForwardDiff.Dual) = _anynz(ForwardDiff.value(x)) || any(_anynz, ForwardDiff.partials(x).values)
@inline _hasder(::Real) = false
@inline _hasder(x::ForwardDiff.Dual) = any(_anynz, ForwardDiff.partials(x).values) || _hasder(ForwardDiff.value(x))

end # module DualIFT
