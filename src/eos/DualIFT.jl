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

# ---- Preallocated workspace for zero-allocation 2nd-order nested Dual IFT solves ----
struct IFT2Workspace{S,V}
    A00::Matrix{Float64}
    dA0::Vector{Matrix{Float64}}
    nz0::Vector{Bool}
    X00::Matrix{Float64}
    U00::Matrix{Float64}
    Rbuf0::Matrix{Float64}
    Rc0::Vector{Matrix{Float64}}
    Av::Matrix{V}
    dA1::Vector{Matrix{V}}
    nz1::Vector{Bool}
    Xv::Matrix{V}
    U1::Matrix{V}
    Rbuf1::Matrix{V}
    Rc1::Vector{Matrix{V}}
    out::Matrix{S}
end

function IFT2Workspace(::Type{S}, m::Int, k::Int) where {Tag1,Tag2,C2,V<:ForwardDiff.Dual{Tag2,Float64,C2},C1,S<:ForwardDiff.Dual{Tag1,V,C1}}
    return IFT2Workspace{S,V}(
        Matrix{Float64}(undef, m, m),
        [Matrix{Float64}(undef, m, m) for _ in 1:C2],
        fill(false, C2),
        Matrix{Float64}(undef, m, k),
        Matrix{Float64}(undef, m, k),
        Matrix{Float64}(undef, m, k),
        [Matrix{Float64}(undef, m, k) for _ in 1:C2],
        Matrix{V}(undef, m, m),
        [Matrix{V}(undef, m, m) for _ in 1:C1],
        fill(false, C1),
        Matrix{V}(undef, m, k),
        Matrix{V}(undef, m, k),
        Matrix{V}(undef, m, k),
        [Matrix{V}(undef, m, k) for _ in 1:C1],
        Matrix{S}(undef, m, k),
    )
end

@inline function _solve_f64_into!(dest::Matrix{Float64}, F::LU{Float64}, X::Matrix{Float64})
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
    ldiv!(F, dest)
    return dest
end

function _solve_lvl1_into!(dest::Matrix{V}, ws::IFT2Workspace{S,V}, F0::LU{Float64},
                           X::Matrix{V}) where {Tag2,C2,V<:ForwardDiff.Dual{Tag2,Float64,C2},S}
    m, k = size(X)
    X00 = ws.X00; U00 = ws.U00; Rbuf0 = ws.Rbuf0; Rc0 = ws.Rc0
    @inbounds for q in 1:k, i in 1:m
        X00[i, q] = ForwardDiff.value(X[i, q])
    end
    _solve_f64_into!(U00, F0, X00)
    u0_fin = all(isfinite, U00)
    @inbounds for c2 in 1:C2
        if !ws.nz0[c2] && u0_fin
            has_x = false
            for q in 1:k, i in 1:m
                px = ForwardDiff.partials(X[i, q])[c2]
                if px != 0.0 || !isfinite(px)
                    has_x = true
                    break
                end
            end
            if !has_x
                fill!(Rc0[c2], 0.0)
                continue
            end
            for q in 1:k, i in 1:m
                Rbuf0[i, q] = ForwardDiff.partials(X[i, q])[c2]
            end
            _solve_f64_into!(Rc0[c2], F0, Rbuf0)
            continue
        end
        if ws.nz0[c2]
            dAc = ws.dA0[c2]
            for q in 1:k, i in 1:m
                sacc = ForwardDiff.partials(X[i, q])[c2]
                for j in 1:m
                    sacc = sacc - dAc[i, j] * U00[j, q]
                end
                Rbuf0[i, q] = sacc
            end
        else
            for q in 1:k, i in 1:m
                Rbuf0[i, q] = ForwardDiff.partials(X[i, q])[c2]
            end
        end
        _solve_f64_into!(Rc0[c2], F0, Rbuf0)
    end
    @inbounds for q in 1:k, i in 1:m
        dest[i, q] = ForwardDiff.Dual{Tag2}(U00[i, q], ForwardDiff.Partials{C2,Float64}(ntuple(c2 -> Rc0[c2][i, q], Val(C2))))
    end
    return dest
end

function ift_solve_2nd!(ws::IFT2Workspace{S,V}, A::Matrix{S},
                        X::Matrix{S}) where {Tag1,Tag2,C2,V<:ForwardDiff.Dual{Tag2,Float64,C2},C1,S<:ForwardDiff.Dual{Tag1,V,C1}}
    m, k = size(X)
    Av = ws.Av; A00 = ws.A00
    @inbounds for j in 1:m, i in 1:m
        v = ForwardDiff.value(A[i, j])
        Av[i, j] = v
        A00[i, j] = ForwardDiff.value(v)
    end
    all(isfinite, A00) || return nothing
    F0 = lu!(A00; check = false)
    issuccess(F0) || return nothing

    @inbounds for c2 in 1:C2
        flag = false
        for j in 1:m, i in 1:m
            pc = ForwardDiff.partials(Av[i, j])[c2]
            if pc != 0.0 || !isfinite(pc)
                flag = true
                break
            end
        end
        ws.nz0[c2] = flag
        if flag
            M0 = ws.dA0[c2]
            for j in 1:m, i in 1:m
                M0[i, j] = ForwardDiff.partials(Av[i, j])[c2]
            end
        end
    end

    @inbounds for c1 in 1:C1
        flag = false
        for j in 1:m, i in 1:m
            pc = ForwardDiff.partials(A[i, j])[c1]
            if _anynz(pc) || !_allfinite(pc)
                flag = true
                break
            end
        end
        ws.nz1[c1] = flag
        if flag
            M1 = ws.dA1[c1]
            for j in 1:m, i in 1:m
                M1[i, j] = ForwardDiff.partials(A[i, j])[c1]
            end
        end
    end

    Xv = ws.Xv; U1 = ws.U1; Rbuf1 = ws.Rbuf1; Rc1 = ws.Rc1
    @inbounds for q in 1:k, i in 1:m
        Xv[i, q] = ForwardDiff.value(X[i, q])
    end
    _solve_lvl1_into!(U1, ws, F0, Xv)
    u1_fin = all(_allfinite, U1)
    zV = zero(V)

    @inbounds for c1 in 1:C1
        if !ws.nz1[c1] && u1_fin
            has_x = false
            for q in 1:k, i in 1:m
                px = ForwardDiff.partials(X[i, q])[c1]
                if _anynz(px) || !_allfinite(px)
                    has_x = true
                    break
                end
            end
            if !has_x
                fill!(Rc1[c1], zV)
                continue
            end
            for q in 1:k, i in 1:m
                Rbuf1[i, q] = ForwardDiff.partials(X[i, q])[c1]
            end
            _solve_lvl1_into!(Rc1[c1], ws, F0, Rbuf1)
            continue
        end
        if ws.nz1[c1]
            dAc = ws.dA1[c1]
            for q in 1:k, i in 1:m
                sacc = ForwardDiff.partials(X[i, q])[c1]
                for j in 1:m
                    sacc = sacc - dAc[i, j] * U1[j, q]
                end
                Rbuf1[i, q] = sacc
            end
        else
            for q in 1:k, i in 1:m
                Rbuf1[i, q] = ForwardDiff.partials(X[i, q])[c1]
            end
        end
        _solve_lvl1_into!(Rc1[c1], ws, F0, Rbuf1)
    end

    out = ws.out
    @inbounds for q in 1:k, i in 1:m
        out[i, q] = ForwardDiff.Dual{Tag1}(U1[i, q], ForwardDiff.Partials{C1,V}(ntuple(c1 -> Rc1[c1][i, q], Val(C1))))
    end
    return out
end

end # module DualIFT
