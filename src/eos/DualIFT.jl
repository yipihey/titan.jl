"""
Implicit-function-theorem linear solves over `Float64` or (nested) `ForwardDiff.Dual` value types, shared by
the CR atom (`ModelAtom`) and the metal-field lift of `FreeEnergyEOS`.  Moved verbatim from `ModelAtom`; the
routines are generic over any nesting depth of Duals.
"""
module DualIFT

using LinearAlgebra
using ForwardDiff

@inline _allfinite(x::Float64) = isfinite(x)
@inline _allfinite(x::ForwardDiff.Dual) = _allfinite(ForwardDiff.value(x)) && all(_allfinite, ForwardDiff.partials(x).values)

# Does `x` carry any derivative information (a nonzero partial at any nesting level)?  `_anynz` is "value or partial nonzero".
@inline _anynz(x::Float64) = x != 0.0
@inline _anynz(x::ForwardDiff.Dual) = _anynz(ForwardDiff.value(x)) || any(_anynz, ForwardDiff.partials(x).values)
@inline _hasder(::Real) = false
@inline _hasder(x::ForwardDiff.Dual) = any(_anynz, ForwardDiff.partials(x).values) || _hasder(ForwardDiff.value(x))

# Lock-free, zero-OpenBLAS in-place partial-pivoted LU for small dense `m × m` matrices (`m <= 32`),
# eliminating OpenBLAS `dgetrf`/`dgetrs` FFI overhead and `blas_memory_alloc` mutex contention across worker threads
# while maintaining bit-identical operation order across `Float64`, 1st-order `Dual`, and nested `IFTWorkspace` solves.
@inline function _lu_small!(A::Matrix{Float64}, piv::Vector{LinearAlgebra.BlasInt})::Bool
    m = size(A, 1)
    size(A, 2) == m && length(piv) == m || throw(DimensionMismatch("invalid small LU dimensions"))
    @inbounds for j in 1:m
        ip = j
        amax = abs(A[j, j])
        for i in (j + 1):m
            a = abs(A[i, j])
            if a > amax
                amax = a
                ip = i
            end
        end
        piv[j] = LinearAlgebra.BlasInt(ip)
        if ip != j
            for c in 1:m
                A[j, c], A[ip, c] = A[ip, c], A[j, c]
            end
        end
        d = A[j, j]
        (d == 0.0 || !isfinite(d)) && return false
        # A subnormal pivot can have an infinite reciprocal even though
        # partial pivoting bounds every multiplier by one.
        if abs(d) < floatmin(Float64)
            @simd for i in (j + 1):m
                A[i, j] /= d
            end
        else
            inv_d = inv(d)
            @simd for i in (j + 1):m
                A[i, j] *= inv_d
            end
        end
        i_lo = 0
        i_hi = 0
        for i in (j + 1):m
            if A[i, j] != 0.0
                i_lo == 0 && (i_lo = i)
                i_hi = i
            end
        end
        i_lo == 0 && continue
        for c in (j + 1):m
            ajc = A[j, c]
            ajc == 0.0 && continue
            @simd for i in i_lo:i_hi
                A[i, c] -= A[i, j] * ajc
            end
        end
    end
    return true
end

@inline function _ldiv_small_column!(A,piv,X,c,m)
    @inbounds begin
        for j in 1:m
            ip = Int(piv[j])
            if ip != j
                X[j, c], X[ip, c] = X[ip, c], X[j, c]
            end
        end
        for j in 1:(m - 1)
            xj = X[j, c]
            xj == 0.0 && continue
            @simd for i in (j + 1):m
                X[i, c] -= A[i, j] * xj
            end
        end
        for j in m:-1:1
            xj = X[j, c] / A[j, j]
            X[j, c] = xj
            xj == 0.0 && continue
            @simd for i in 1:(j - 1)
                X[i, c] -= A[i, j] * xj
            end
        end
    end
    return nothing
end

@inline function _ldiv_small_2cols!(A, piv, X, c1::Int, c2::Int, m::Int)
    @inbounds begin
        for j in 1:m
            ip = Int(piv[j])
            if ip != j
                X[j, c1], X[ip, c1] = X[ip, c1], X[j, c1]
                X[j, c2], X[ip, c2] = X[ip, c2], X[j, c2]
            end
        end
        for j in 1:(m - 1)
            x1 = X[j, c1]; x2 = X[j, c2]
            if (x1 != 0.0) & (x2 != 0.0)
                @simd for i in (j + 1):m
                    aij = A[i, j]
                    X[i, c1] -= aij * x1
                    X[i, c2] -= aij * x2
                end
            elseif x1 != 0.0
                @simd for i in (j + 1):m
                    X[i, c1] -= A[i, j] * x1
                end
            elseif x2 != 0.0
                @simd for i in (j + 1):m
                    X[i, c2] -= A[i, j] * x2
                end
            end
        end
        for j in m:-1:1
            ajj = A[j, j]
            x1 = X[j, c1] / ajj; X[j, c1] = x1
            x2 = X[j, c2] / ajj; X[j, c2] = x2
            j == 1 && break
            if (x1 != 0.0) & (x2 != 0.0)
                @simd for i in 1:(j - 1)
                    aij = A[i, j]
                    X[i, c1] -= aij * x1
                    X[i, c2] -= aij * x2
                end
            elseif x1 != 0.0
                @simd for i in 1:(j - 1)
                    X[i, c1] -= A[i, j] * x1
                end
            elseif x2 != 0.0
                @simd for i in 1:(j - 1)
                    X[i, c2] -= A[i, j] * x2
                end
            end
        end
    end
    return nothing
end

@inline function _ldiv_small_4cols!(A, piv, X, c1::Int, c2::Int, c3::Int, c4::Int, m::Int)
    @inbounds begin
        for j in 1:m
            ip = Int(piv[j])
            if ip != j
                X[j, c1], X[ip, c1] = X[ip, c1], X[j, c1]
                X[j, c2], X[ip, c2] = X[ip, c2], X[j, c2]
                X[j, c3], X[ip, c3] = X[ip, c3], X[j, c3]
                X[j, c4], X[ip, c4] = X[ip, c4], X[j, c4]
            end
        end
        for j in 1:(m - 1)
            x1 = X[j, c1]; x2 = X[j, c2]; x3 = X[j, c3]; x4 = X[j, c4]
            if (x1 != 0.0) & (x2 != 0.0) & (x3 != 0.0) & (x4 != 0.0)
                @simd for i in (j + 1):m
                    aij = A[i, j]
                    X[i, c1] -= aij * x1
                    X[i, c2] -= aij * x2
                    X[i, c3] -= aij * x3
                    X[i, c4] -= aij * x4
                end
            elseif (x1 != 0.0) | (x2 != 0.0) | (x3 != 0.0) | (x4 != 0.0)
                x1 != 0.0 && @simd for i in (j + 1):m; X[i, c1] -= A[i, j] * x1; end
                x2 != 0.0 && @simd for i in (j + 1):m; X[i, c2] -= A[i, j] * x2; end
                x3 != 0.0 && @simd for i in (j + 1):m; X[i, c3] -= A[i, j] * x3; end
                x4 != 0.0 && @simd for i in (j + 1):m; X[i, c4] -= A[i, j] * x4; end
            end
        end
        for j in m:-1:1
            ajj = A[j, j]
            x1 = X[j, c1] / ajj; X[j, c1] = x1
            x2 = X[j, c2] / ajj; X[j, c2] = x2
            x3 = X[j, c3] / ajj; X[j, c3] = x3
            x4 = X[j, c4] / ajj; X[j, c4] = x4
            j == 1 && break
            if (x1 != 0.0) & (x2 != 0.0) & (x3 != 0.0) & (x4 != 0.0)
                @simd for i in 1:(j - 1)
                    aij = A[i, j]
                    X[i, c1] -= aij * x1
                    X[i, c2] -= aij * x2
                    X[i, c3] -= aij * x3
                    X[i, c4] -= aij * x4
                end
            elseif (x1 != 0.0) | (x2 != 0.0) | (x3 != 0.0) | (x4 != 0.0)
                x1 != 0.0 && @simd for i in 1:(j - 1); X[i, c1] -= A[i, j] * x1; end
                x2 != 0.0 && @simd for i in 1:(j - 1); X[i, c2] -= A[i, j] * x2; end
                x3 != 0.0 && @simd for i in 1:(j - 1); X[i, c3] -= A[i, j] * x3; end
                x4 != 0.0 && @simd for i in 1:(j - 1); X[i, c4] -= A[i, j] * x4; end
            end
        end
    end
    return nothing
end

@inline function _ldiv_small!(A::Matrix{Float64}, piv::Vector{LinearAlgebra.BlasInt}, X::AbstractMatrix{Float64})
    m, nrhs = size(X)
    Base.require_one_based_indexing(X)
    size(A) == (m,m) && length(piv) == m || throw(DimensionMismatch("incompatible small LU solve"))
    c = 1
    @inbounds while c + 3 <= nrhs
        _ldiv_small_4cols!(A, piv, X, c, c + 1, c + 2, c + 3, m)
        c += 4
    end
    @inbounds if c + 1 <= nrhs
        _ldiv_small_2cols!(A, piv, X, c, c + 1, m)
        c += 2
    end
    @inbounds if c <= nrhs
        _ldiv_small_column!(A, piv, X, c, m)
    end
    return X
end

@inline function _ldiv_small_cols!(A::Matrix{Float64}, piv::Vector{LinearAlgebra.BlasInt},
                                   X::Matrix{Float64}, mask::UInt64)
    m = size(A, 1)
    size(A,2) == m && length(piv) == m && size(X,1) == m &&
        (64 - leading_zeros(mask)) <= size(X,2) || throw(DimensionMismatch("invalid masked small LU solve"))
    rem = mask
    @inbounds while count_ones(rem) >= 4
        c1 = trailing_zeros(rem) + 1; rem &= rem - UInt64(1)
        c2 = trailing_zeros(rem) + 1; rem &= rem - UInt64(1)
        c3 = trailing_zeros(rem) + 1; rem &= rem - UInt64(1)
        c4 = trailing_zeros(rem) + 1; rem &= rem - UInt64(1)
        _ldiv_small_4cols!(A, piv, X, c1, c2, c3, c4, m)
    end
    @inbounds if count_ones(rem) >= 2
        c1 = trailing_zeros(rem) + 1; rem &= rem - UInt64(1)
        c2 = trailing_zeros(rem) + 1; rem &= rem - UInt64(1)
        _ldiv_small_2cols!(A, piv, X, c1, c2, m)
    end
    @inbounds if rem != UInt64(0)
        c1 = trailing_zeros(rem) + 1
        _ldiv_small_column!(A, piv, X, c1, m)
    end
    return X
end

@inline function _ift_factor(Av::Matrix{Float64})
    all(isfinite, Av) || return nothing
    m = size(Av, 1)
    Ac = copy(Av)
    piv = Vector{LinearAlgebra.BlasInt}(undef, m)
    _lu_small!(Ac, piv) || return nothing
    return LU{Float64,Matrix{Float64},Vector{LinearAlgebra.BlasInt}}(Ac, piv, zero(LinearAlgebra.BlasInt))
end

struct _DualLU{Tag,V,C,FV}
    F::FV
    dA::Vector{Matrix{V}}
    nz::Vector{Bool}
end

function _ift_factor(A::Matrix{ForwardDiff.Dual{Tag,V,C}}) where {Tag,V,C}
    m = size(A, 1)
    Av = Matrix{V}(undef, m, m)
    @inbounds for j in 1:m, i in 1:m
        Av[i, j] = ForwardDiff.value(A[i, j])
    end
    F = _ift_factor(Av)
    F === nothing && return nothing
    dA = Vector{Matrix{V}}(undef, C)
    nz = fill(false, C)
    empty_m = Matrix{V}(undef, 0, 0)
    @inbounds for c in 1:C
        flag = false
        for j in 1:m, i in 1:m
            pc = ForwardDiff.partials(A[i, j])[c]
            if _anynz(pc) || !_allfinite(pc)
                flag = true
                break
            end
        end
        nz[c] = flag
        if flag
            M = Matrix{V}(undef, m, m)
            for j in 1:m, i in 1:m
                M[i, j] = ForwardDiff.partials(A[i, j])[c]
            end
            dA[c] = M
        else
            dA[c] = empty_m
        end
    end
    return _DualLU{Tag,V,C,typeof(F)}(F, dA, nz)
end

@inline function _ift_solve(F::LU{Float64}, X::Matrix{Float64})
    m, k = size(X)
    all_zero = true
    @inbounds for j in 1:k, i in 1:m
        x = X[i, j]
        if x != 0.0 || !isfinite(x)
            all_zero = false
            break
        end
    end
    all_zero && return zeros(Float64, m, k)
    Y = copy(X)
    _ldiv_small!(getfield(F, :factors), getfield(F, :ipiv), Y)
    return Y
end

function _ift_solve(F::_DualLU{Tag,V,C}, X::Matrix{ForwardDiff.Dual{Tag,V,C}}) where {Tag,V,C}
    m, k = size(X)
    Xv = Matrix{V}(undef, m, k)
    @inbounds for j in 1:k, i in 1:m
        Xv[i, j] = ForwardDiff.value(X[i, j])
    end
    U = _ift_solve(F.F, Xv)
    u_fin = all(_allfinite, U)
    Rc = Vector{Matrix{V}}(undef, C)
    zmat = Matrix{V}(undef, 0, 0)
    has_zmat = false
    Rbuf = Matrix{V}(undef, m, k)
    @inbounds for c in 1:C
        if !F.nz[c] && u_fin
            has_x = false
            for q in 1:k, i in 1:m
                px = ForwardDiff.partials(X[i, q])[c]
                if _anynz(px) || !_allfinite(px)
                    has_x = true
                    break
                end
            end
            if !has_x
                if !has_zmat
                    zmat = zeros(V, m, k)
                    has_zmat = true
                end
                Rc[c] = zmat
                continue
            end
            for q in 1:k, i in 1:m
                Rbuf[i, q] = ForwardDiff.partials(X[i, q])[c]
            end
            Rc[c] = _ift_solve(F.F, Rbuf)
            continue
        end
        if F.nz[c]
            dAc = F.dA[c]
            for q in 1:k, i in 1:m
                sacc = ForwardDiff.partials(X[i, q])[c]
                for j in 1:m
                    sacc = sacc - dAc[i, j] * U[j, q]
                end
                Rbuf[i, q] = sacc
            end
        else
            for q in 1:k, i in 1:m
                Rbuf[i, q] = ForwardDiff.partials(X[i, q])[c]
            end
        end
        Rc[c] = _ift_solve(F.F, Rbuf)
    end
    out = Matrix{ForwardDiff.Dual{Tag,V,C}}(undef, m, k)
    @inbounds for q in 1:k, i in 1:m
        out[i, q] = ForwardDiff.Dual{Tag}(U[i, q], ForwardDiff.Partials{C,V}(ntuple(c -> Rc[c][i, q], Val(C))))
    end
    return out
end

# ---- Unified recursive preallocated workspace for arbitrary-depth nested Dual IFT solves ----
mutable struct _IFTBaseWS
    valid::Bool
    A0::Matrix{Float64}
    A0_cache::Matrix{Float64}
    F0_ipiv::Vector{LinearAlgebra.BlasInt}
end
_IFTBaseWS(m::Int, ::Int) = _IFTBaseWS(false, Matrix{Float64}(undef, m, m), Matrix{Float64}(undef, m, m),
                                       Vector{LinearAlgebra.BlasInt}(undef, m))

struct IFTWorkspace{S,V,SUB}
    Av::Matrix{V}
    dA::Vector{Matrix{V}}
    nz::Vector{Bool}
    Xv::Matrix{V}
    U::Matrix{V}
    Rbuf::Matrix{V}
    Rc::Vector{Matrix{V}}
    out::Matrix{S}
    sub::SUB
end

function IFTWorkspace(::Type{S}, m::Int, k::Int) where {Tag,V,C,S<:ForwardDiff.Dual{Tag,V,C}}
    sub = V === Float64 ? _IFTBaseWS(m, k) : IFTWorkspace(V, m, k)
    return IFTWorkspace{S,V,typeof(sub)}(
        Matrix{V}(undef, m, m),
        [Matrix{V}(undef, m, m) for _ in 1:C],
        fill(false, C),
        Matrix{V}(undef, m, k),
        Matrix{V}(undef, m, k),
        Matrix{V}(undef, m, k),
        [Matrix{V}(undef, m, k) for _ in 1:C],
        Matrix{S}(undef, m, k),
        sub,
    )
end

@inline function _ift_ws_factor!(ws::_IFTBaseWS, A::Matrix{Float64})
    if ws.valid && A == ws.A0_cache
        return LU{Float64,Matrix{Float64},Vector{LinearAlgebra.BlasInt}}(ws.A0, ws.F0_ipiv, zero(LinearAlgebra.BlasInt))
    end
    if !all(isfinite, A)
        ws.valid = false
        return nothing
    end
    copyto!(ws.A0, A)
    if !_lu_small!(ws.A0, ws.F0_ipiv)
        ws.valid = false
        return nothing
    end
    copyto!(ws.A0_cache, A)
    ws.valid = true
    return LU{Float64,Matrix{Float64},Vector{LinearAlgebra.BlasInt}}(ws.A0, ws.F0_ipiv, zero(LinearAlgebra.BlasInt))
end

function _ift_ws_factor!(ws::IFTWorkspace{S,V}, A::Matrix{S}) where {Tag,V,C,S<:ForwardDiff.Dual{Tag,V,C}}
    m = size(A, 1)
    Av = ws.Av
    @inbounds for j in 1:m, i in 1:m
        Av[i, j] = ForwardDiff.value(A[i, j])
    end
    F0 = _ift_ws_factor!(ws.sub, Av)
    F0 === nothing && return nothing
    @inbounds for c in 1:C
        flag = false
        for j in 1:m, i in 1:m
            pc = ForwardDiff.partials(A[i, j])[c]
            if _anynz(pc) || !_allfinite(pc)
                flag = true
                break
            end
        end
        ws.nz[c] = flag
        if flag
            Mc = ws.dA[c]
            for j in 1:m, i in 1:m
                Mc[i, j] = ForwardDiff.partials(A[i, j])[c]
            end
        end
    end
    return F0
end

@inline function _ift_ws_solve!(dest::Matrix{Float64}, ::_IFTBaseWS, F0::LU{Float64}, X::Matrix{Float64})
    m, k = size(X)
    all_zero = true
    @inbounds for j in 1:k, i in 1:m
        x = X[i, j]
        if x != 0.0 || !isfinite(x)
            all_zero = false
            break
        end
    end
    if all_zero
        fill!(dest, 0.0)
        return dest
    end
    copyto!(dest, X)
    _ldiv_small!(getfield(F0, :factors), getfield(F0, :ipiv), dest)
    return dest
end

function _ift_ws_solve!(dest::Matrix{S}, ws::IFTWorkspace{S,V}, F0::LU{Float64},
                        X::Matrix{S}) where {Tag,V,C,S<:ForwardDiff.Dual{Tag,V,C}}
    m, k = size(X)
    Xv = ws.Xv; U = ws.U; Rbuf = ws.Rbuf; Rc = ws.Rc
    @inbounds for q in 1:k, i in 1:m
        Xv[i, q] = ForwardDiff.value(X[i, q])
    end
    _ift_ws_solve!(U, ws.sub, F0, Xv)
    u_fin = all(_allfinite, U)
    zV = zero(V)
    @inbounds for c in 1:C
        if !ws.nz[c] && u_fin
            has_x = false
            for q in 1:k, i in 1:m
                px = ForwardDiff.partials(X[i, q])[c]
                if _anynz(px) || !_allfinite(px)
                    has_x = true
                    break
                end
            end
            if !has_x
                fill!(Rc[c], zV)
                continue
            end
            for q in 1:k, i in 1:m
                Rbuf[i, q] = ForwardDiff.partials(X[i, q])[c]
            end
            _ift_ws_solve!(Rc[c], ws.sub, F0, Rbuf)
            continue
        end
        if ws.nz[c]
            dAc = ws.dA[c]
            for q in 1:k, i in 1:m
                sacc = ForwardDiff.partials(X[i, q])[c]
                for j in 1:m
                    dij = dAc[i, j]
                    if !u_fin || _anynz(dij) || !_allfinite(dij)
                        sacc = sacc - dij * U[j, q]
                    end
                end
                Rbuf[i, q] = sacc
            end
        else
            for q in 1:k, i in 1:m
                Rbuf[i, q] = ForwardDiff.partials(X[i, q])[c]
            end
        end
        _ift_ws_solve!(Rc[c], ws.sub, F0, Rbuf)
    end
    @inbounds for q in 1:k, i in 1:m
        dest[i, q] = ForwardDiff.Dual{Tag}(U[i, q], ForwardDiff.Partials{C,V}(ntuple(c -> Rc[c][i, q], Val(C))))
    end
    return dest
end

function ift_solve!(ws::IFTWorkspace{S}, A::Matrix{S}, X::Matrix{S}) where {S<:ForwardDiff.Dual}
    F0 = _ift_ws_factor!(ws, A)
    F0 === nothing && return nothing
    return _ift_ws_solve!(ws.out, ws, F0, X)
end

end # module DualIFT
