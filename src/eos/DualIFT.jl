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

@inline function _ift_factor(Av::Matrix{Float64})
    all(isfinite, Av) || return nothing
    F = lu!(copy(Av); check = false)
    return issuccess(F) ? F : nothing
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
    ldiv!(F, Y)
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
    F0 = lu!(ws.A0; check = false)
    if !issuccess(F0)
        ws.valid = false
        return nothing
    end
    copyto!(ws.A0_cache, A)
    copyto!(ws.F0_ipiv, F0.ipiv)
    ws.valid = true
    return F0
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
    ldiv!(F0, dest)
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
