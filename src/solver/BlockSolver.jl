"""
Zero-global block-pentadiagonal linear solver with two-sided Ruiz equilibration.

Solves `(D_r J_b D_c) y = D_r b`, `x = D_c y` for block-pentadiagonal matrices
`E = (Em2, Em1, E00, Ep1, Ep2)` with arbitrary runtime block size `neqn × neqn`
over `nb` blocks. Reusable across direct solves and right-preconditioned GMRES.
"""
module BlockSolver

using LinearAlgebra

mutable struct PentaSolver
    neqn::Int
    nb::Int
    # Ruiz row/column scaling vectors (length neqn * nb)
    dr::Vector{Float64}
    dc::Vector{Float64}
    rm::Vector{Float64}
    cm::Vector{Float64}
    # Equilibrated & factored blocks: each (neqn, neqn, nb)
    L2::Array{Float64,3}
    L1::Array{Float64,3}
    D::Array{Float64,3}
    U1::Array{Float64,3}
    U2::Array{Float64,3}
    piv::Matrix{Int}
    # Scratch vector for solve!
    y::Matrix{Float64}
    minpiv::Float64
    # Exact block lower-triangular Schur partition for decoupled scalar chains (e.g. passive Y_nuc rows)
    mc::Int
    npass::Int
    core_idx::Vector{Int}
    pass_idx::Vector{Int}
    E_ref::NTuple{5,Array{Float64,3}}
    sp_l2::Matrix{Float64}
    sp_l1::Matrix{Float64}
    sp_d::Matrix{Float64}
    sp_u1::Matrix{Float64}
    sp_u2::Matrix{Float64}
    sp_z::Vector{Float64}
    # Compact Ruiz scratch buffers for mc × mc Schur core (length neqn * nb)
    dr_c::Vector{Float64}
    dc_c::Vector{Float64}
end

function PentaSolver(neqn::Int, nb::Int)
    n = neqn * nb
    empty_E = ntuple(_ -> Array{Float64,3}(undef, 0, 0, 0), 5)
    return PentaSolver(
        neqn, nb,
        ones(n), ones(n), zeros(n), zeros(n),
        zeros(neqn, neqn, nb), zeros(neqn, neqn, nb), zeros(neqn, neqn, nb),
        zeros(neqn, neqn, nb), zeros(neqn, neqn, nb),
        zeros(Int, neqn, nb),
        zeros(neqn, nb),
        Inf,
        neqn, 0, collect(1:neqn), Int[], empty_E,
        zeros(nb, neqn), zeros(nb, neqn), zeros(nb, neqn), zeros(nb, neqn), zeros(nb, neqn),
        zeros(nb),
        ones(n), ones(n),
    )
end

@inline function _scale_rc(v::Float64, sr::Float64, sc::Float64)
    v == 0.0 && return 0.0
    s1 = ifelse(abs(v) >= 1.0, min(sr, sc), max(sr, sc))
    s2 = ifelse(abs(v) >= 1.0, max(sr, sc), min(sr, sc))
    return (v * s1) * s2
end

"""Two-sided Ruiz equilibration: `dr`, `dc` make row/col max-norms of `D_r J_b D_c` approach 1."""
function ruiz!(S::PentaSolver, E::NTuple{5,Array{Float64,3}}; sweeps::Int = 15, tol::Float64 = 1e-3)
    neqn, nb = S.neqn, S.nb
    n = neqn * nb
    dr, dc, rm, cm = S.dr, S.dc, S.rm, S.cm
    fill!(dr, 1.0)
    fill!(dc, 1.0)
    used = 0
    for sw in 1:sweeps
        fill!(rm, 0.0)
        fill!(cm, 0.0)
        @inbounds for b_idx in 1:5
            o = b_idx - 3
            M = E[b_idx]
            kb_lo = max(1, 1 - o)
            kb_hi = min(nb, nb - o)
            for kb in kb_lo:kb_hi
                cb = kb + o
                r0 = (kb - 1) * neqn
                c0 = (cb - 1) * neqn
                for j in 1:neqn
                    c   = c0 + j
                    dcj = dc[c]
                    cmx = cm[c]
                    @simd for i in 1:neqn
                        r = r0 + i
                        v = M[i, j, kb]
                        a = ifelse(isfinite(v), _scale_rc(abs(v), dr[r], dcj), 0.0)
                        rm[r] = ifelse(a > rm[r], a, rm[r])
                        cmx   = ifelse(a > cmx, a, cmx)
                    end
                    cm[c] = cmx
                end
            end
        end
        done = true
        @inbounds for r in 1:n
            if (rm[r] > 0.0 && abs(rm[r] - 1.0) > tol) || (cm[r] > 0.0 && abs(cm[r] - 1.0) > tol)
                done = false
                break
            end
        end
        done && break
        used = sw
        @inbounds @simd for r in 1:n
            dr[r] = ifelse(rm[r] > 0.0, clamp(dr[r] / sqrt(rm[r]), 1.0e-290, 1.0e290), dr[r])
            dc[r] = ifelse(cm[r] > 0.0, clamp(dc[r] / sqrt(cm[r]), 1.0e-290, 1.0e290), dc[r])
        end
    end
    return used
end

# In-place dense LU with partial pivoting on A[:, :, kb]
@inline function _lu_block!(A::Array{Float64,3}, piv::Matrix{Int}, kb::Int, m::Int)
    mn = Inf
    @inbounds for j in 1:m
        ip = j
        amax = abs(A[j, j, kb])
        for i in (j + 1):m
            a = abs(A[i, j, kb])
            if a > amax
                amax = a
                ip = i
            end
        end
        piv[j, kb] = ip
        if ip != j
            for c in 1:m
                A[j, c, kb], A[ip, c, kb] = A[ip, c, kb], A[j, c, kb]
            end
        end
        d = A[j, j, kb]
        mn = min(mn, abs(d))
        (d == 0.0 || !isfinite(d)) && return 0.0
        id = inv(d)
        for i in (j + 1):m
            A[i, j, kb] *= id
        end
        for c in (j + 1):m
            ajc = A[j, c, kb]
            ajc == 0.0 && continue
            @simd for i in (j + 1):m
                A[i, c, kb] -= A[i, j, kb] * ajc
            end
        end
    end
    return mn
end

# Solve L U X = X in place for m × m block X[:, :, kb]
@inline function _lus_mat!(X::Array{Float64,3}, A::Array{Float64,3}, piv::Matrix{Int}, kb::Int, m::Int)
    @inbounds for c in 1:m
        for j in 1:m
            ip = piv[j, kb]
            ip != j && ((X[j, c, kb], X[ip, c, kb]) = (X[ip, c, kb], X[j, c, kb]))
        end
        for j in 1:m
            xj = X[j, c, kb]
            xj == 0.0 && continue
            @simd for i in (j + 1):m
                X[i, c, kb] -= A[i, j, kb] * xj
            end
        end
        for j in m:-1:1
            X[j, c, kb] /= A[j, j, kb]
            xj = X[j, c, kb]
            @simd for i in 1:(j - 1)
                X[i, c, kb] -= A[i, j, kb] * xj
            end
        end
    end
    return nothing
end

# Solve L U y = y in place for column y[:, kb]
@inline function _lus_vec!(y::Matrix{Float64}, A::Array{Float64,3}, piv::Matrix{Int}, kb::Int, m::Int)
    @inbounds begin
        for j in 1:m
            ip = piv[j, kb]
            ip != j && ((y[j, kb], y[ip, kb]) = (y[ip, kb], y[j, kb]))
        end
        for j in 1:m
            yj = y[j, kb]
            yj == 0.0 && continue
            @simd for i in (j + 1):m
                y[i, kb] -= A[i, j, kb] * yj
            end
        end
        for j in m:-1:1
            y[j, kb] /= A[j, j, kb]
            yj = y[j, kb]
            @simd for i in 1:(j - 1)
                y[i, kb] -= A[i, j, kb] * yj
            end
        end
    end
    return nothing
end

# Fast contiguous SIMD Ruiz equilibration on packed mc × mc core blocks (L2, L1, D, U1, U2)
function _ruiz_core!(S::PentaSolver, mc::Int; sweeps::Int = 15, tol::Float64 = 1e-3)
    nb = S.nb
    nc = mc * nb
    drc, dcc, rm, cm = S.dr_c, S.dc_c, S.rm, S.cm
    @inbounds for i in 1:nc
        drc[i] = 1.0
        dcc[i] = 1.0
    end
    bands = (S.L2, S.L1, S.D, S.U1, S.U2)
    for _ in 1:sweeps
        @inbounds for i in 1:nc
            rm[i] = 0.0
            cm[i] = 0.0
        end
        @inbounds for b_idx in 1:5
            o = b_idx - 3
            M = bands[b_idx]
            kb_lo = max(1, 1 - o)
            kb_hi = min(nb, nb - o)
            for kb in kb_lo:kb_hi
                cb  = kb + o
                r0  = (kb - 1) * mc
                c0  = (cb - 1) * mc
                for jc in 1:mc
                    c   = c0 + jc
                    dcj = dcc[c]
                    cmx = cm[c]
                    @simd for ic in 1:mc
                        r = r0 + ic
                        a = _scale_rc(abs(M[ic, jc, kb]), drc[r], dcj)
                        rm[r] = ifelse(a > rm[r], a, rm[r])
                        cmx   = ifelse(a > cmx, a, cmx)
                    end
                    cm[c] = cmx
                end
            end
        end
        done = true
        @inbounds for r in 1:nc
            if (rm[r] > 0.0 && abs(rm[r] - 1.0) > tol) || (cm[r] > 0.0 && abs(cm[r] - 1.0) > tol)
                done = false
                break
            end
        end
        done && break
        @inbounds @simd for r in 1:nc
            drc[r] = ifelse(rm[r] > 0.0, clamp(drc[r] / sqrt(rm[r]), 1.0e-290, 1.0e290), drc[r])
            dcc[r] = ifelse(cm[r] > 0.0, clamp(dcc[r] / sqrt(cm[r]), 1.0e-290, 1.0e290), dcc[r])
        end
    end
    return nothing
end

"""Equilibrate and block-LU factorize `E = (Em2, Em1, E00, Ep1, Ep2)`. Returns `ok::Bool`."""
function factorize!(S::PentaSolver, E::NTuple{5,Array{Float64,3}})
    neqn, nb = S.neqn, S.nb
    em2, em1, e00, ep1, ep2 = E
    dr, dc = S.dr, S.dc
    L2, L1, D, U1, U2, piv = S.L2, S.L1, S.D, S.U1, S.U2, S.piv
    S.E_ref = E

    # Detect decoupled lower-triangular scalar columns `p` (`E[i, p, kb] == 0` for all `i != p`, all `kb, o`).
    # Check `o = 0` (`E[3]`) first so coupled core columns exit on `kb = 1` immediately.
    mc = 0
    np = 0
    resize!(S.core_idx, neqn)
    resize!(S.pass_idx, neqn)
    @inbounds for j in 1:neqn
        is_pass = true
        for o_idx in (3, 2, 4, 1, 5)
            o = o_idx - 3
            M = E[o_idx]
            kb_lo = max(1, 1 - o)
            kb_hi = min(nb, nb - o)
            for kb in kb_lo:kb_hi
                for i in 1:neqn
                    if i != j && M[i, j, kb] != 0.0
                        is_pass = false
                        break
                    end
                end
                is_pass || break
            end
            is_pass || break
        end
        if is_pass
            np += 1
            S.pass_idx[np] = j
        else
            mc += 1
            S.core_idx[mc] = j
        end
    end

    mn_pass = Inf
    use_schur = np > 0 && mc > 0
    if use_schur
        # Equilibrate & factorize each decoupled scalar pentadiagonal chain directly in O(nb)
        @inbounds for kp in 1:np
            p = S.pass_idx[kp]
            for kb in 1:nb
                d_raw = e00[p, p, kb]
                if !(isfinite(d_raw) && abs(d_raw) > 0.0)
                    use_schur = false
                    break
                end
                s_p = 1.0 / sqrt(abs(d_raw))
                idx_p = (kb - 1) * neqn + p
                dr[idx_p] = s_p
                dc[idx_p] = s_p
            end
            use_schur || break
            for kb in 1:nb
                sc = dr[(kb - 1) * neqn + p]
                S.sp_l2[kb, kp] = kb > 2      ? _scale_rc(em2[p, p, kb], sc, dc[(kb - 3) * neqn + p]) : 0.0
                S.sp_l1[kb, kp] = kb > 1      ? _scale_rc(em1[p, p, kb], sc, dc[(kb - 2) * neqn + p]) : 0.0
                S.sp_d[kb, kp]  =               _scale_rc(e00[p, p, kb], sc, dc[(kb - 1) * neqn + p])
                S.sp_u1[kb, kp] = kb < nb     ? _scale_rc(ep1[p, p, kb], sc, dc[kb * neqn + p])       : 0.0
                S.sp_u2[kb, kp] = kb < nb - 1 ? _scale_rc(ep2[p, p, kb], sc, dc[(kb + 1) * neqn + p]) : 0.0
            end
            for kb in 1:nb
                dk = S.sp_d[kb, kp]
                ad = abs(dk)
                if !(isfinite(dk) && ad >= 1.0e-13)
                    use_schur = false
                    break
                end
                mn_pass = min(mn_pass, ad)
                inv_d = 1.0 / dk
                u1k = kb < nb     ? S.sp_u1[kb, kp] * inv_d : 0.0
                u2k = kb < nb - 1 ? S.sp_u2[kb, kp] * inv_d : 0.0
                S.sp_u1[kb, kp] = u1k
                S.sp_u2[kb, kp] = u2k
                if kb + 1 <= nb
                    l1 = S.sp_l1[kb + 1, kp]
                    S.sp_d[kb + 1, kp] -= l1 * u1k
                    if kb + 1 < nb
                        S.sp_u1[kb + 1, kp] -= l1 * u2k
                    end
                end
                if kb + 2 <= nb
                    l2 = S.sp_l2[kb + 2, kp]
                    S.sp_l1[kb + 2, kp] -= l2 * u1k
                    S.sp_d[kb + 2, kp]  -= l2 * u2k
                end
            end
            use_schur || break
        end
    end

    if use_schur
        S.mc = mc
        S.npass = np
        cidx = S.core_idx
        # Pack unscaled mc × mc core blocks once, run SIMD _ruiz_core!, and scale in place
        @inbounds for kb in 1:nb
            for jc in 1:mc
                j = cidx[jc]
                for ic in 1:mc
                    i = cidx[ic]
                    v_m2 = kb > 2      ? em2[i, j, kb] : 0.0
                    v_m1 = kb > 1      ? em1[i, j, kb] : 0.0
                    v_0  =               e00[i, j, kb]
                    v_p1 = kb < nb     ? ep1[i, j, kb] : 0.0
                    v_p2 = kb < nb - 1 ? ep2[i, j, kb] : 0.0
                    if !(isfinite(v_m2) && isfinite(v_m1) && isfinite(v_0) && isfinite(v_p1) && isfinite(v_p2))
                        S.minpiv = 0.0
                        return false
                    end
                    L2[ic, jc, kb] = v_m2
                    L1[ic, jc, kb] = v_m1
                    D[ic, jc, kb]  = v_0
                    U1[ic, jc, kb] = v_p1
                    U2[ic, jc, kb] = v_p2
                end
            end
        end
        _ruiz_core!(S, mc)
        drc, dcc = S.dr_c, S.dc_c
        @inbounds for kb in 1:nb
            r0   = (kb - 1) * neqn
            rc0  = (kb - 1) * mc
            for ic in 1:mc
                i = cidx[ic]
                dr[r0 + i] = drc[rc0 + ic]
                dc[r0 + i] = dcc[rc0 + ic]
            end
        end
        @inbounds for kb in 1:nb
            rc0 = (kb - 1) * mc
            for jc in 1:mc
                dc_m2 = kb > 2      ? dcc[(kb - 3) * mc + jc] : 0.0
                dc_m1 = kb > 1      ? dcc[(kb - 2) * mc + jc] : 0.0
                dc_0  =               dcc[rc0 + jc]
                dc_p1 = kb < nb     ? dcc[kb * mc + jc]       : 0.0
                dc_p2 = kb < nb - 1 ? dcc[(kb + 1) * mc + jc] : 0.0
                @simd for ic in 1:mc
                    sc = drc[rc0 + ic]
                    L2[ic, jc, kb] = _scale_rc(L2[ic, jc, kb], sc, dc_m2)
                    L1[ic, jc, kb] = _scale_rc(L1[ic, jc, kb], sc, dc_m1)
                    D[ic, jc, kb]  = _scale_rc(D[ic, jc, kb],  sc, dc_0)
                    U1[ic, jc, kb] = _scale_rc(U1[ic, jc, kb], sc, dc_p1)
                    U2[ic, jc, kb] = _scale_rc(U2[ic, jc, kb], sc, dc_p2)
                end
            end
        end
    else
        mc = neqn
        np = 0
        @inbounds for i in 1:neqn
            S.core_idx[i] = i
        end
        mn_pass = Inf
        S.mc = mc
        S.npass = 0
        ruiz!(S, E)
        @inbounds for kb in 1:nb
            r0 = (kb - 1) * neqn
            for j in 1:neqn
                dc_m2 = kb > 2      ? dc[(kb - 3) * neqn + j] : 0.0
                dc_m1 = kb > 1      ? dc[(kb - 2) * neqn + j] : 0.0
                dc_0  =               dc[(kb - 1) * neqn + j]
                dc_p1 = kb < nb     ? dc[kb * neqn + j]       : 0.0
                dc_p2 = kb < nb - 1 ? dc[(kb + 1) * neqn + j] : 0.0
                for i in 1:neqn
                    sc = dr[r0 + i]
                    L2[i, j, kb] = kb > 2      ? _scale_rc(em2[i, j, kb], sc, dc_m2) : 0.0
                    L1[i, j, kb] = kb > 1      ? _scale_rc(em1[i, j, kb], sc, dc_m1) : 0.0
                    D[i, j, kb]  =               _scale_rc(e00[i, j, kb], sc, dc_0)
                    U1[i, j, kb] = kb < nb     ? _scale_rc(ep1[i, j, kb], sc, dc_p1) : 0.0
                    U2[i, j, kb] = kb < nb - 1 ? _scale_rc(ep2[i, j, kb], sc, dc_p2) : 0.0
                end
            end
        end
    end

    mn = mn_pass
    @inbounds for kb in 1:nb
        mp = _lu_block!(D, piv, kb, mc)
        mn = min(mn, mp)
        if mp == 0.0 || !isfinite(mp)
            S.minpiv = 0.0
            return false
        end
        kb < nb     && _lus_mat!(U1, D, piv, kb, mc)
        kb < nb - 1 && _lus_mat!(U2, D, piv, kb, mc)

        if kb + 1 <= nb
            for c in 1:mc, l in 1:mc
                u1 = U1[l, c, kb]
                if u1 != 0.0
                    @simd for i in 1:mc
                        D[i, c, kb + 1] -= L1[i, l, kb + 1] * u1
                    end
                end
                if kb + 1 < nb
                    u2 = U2[l, c, kb]
                    if u2 != 0.0
                        @simd for i in 1:mc
                            U1[i, c, kb + 1] -= L1[i, l, kb + 1] * u2
                        end
                    end
                end
            end
        end

        if kb + 2 <= nb
            for c in 1:mc, l in 1:mc
                u1 = U1[l, c, kb]
                if u1 != 0.0
                    @simd for i in 1:mc
                        L1[i, c, kb + 2] -= L2[i, l, kb + 2] * u1
                    end
                end
                u2 = U2[l, c, kb]
                if u2 != 0.0
                    @simd for i in 1:mc
                        D[i, c, kb + 2] -= L2[i, l, kb + 2] * u2
                    end
                end
            end
        end
    end
    S.minpiv = mn
    return isfinite(mn) && mn > 0.0
end

"""Solve `J_b * x = b` using the cached Ruiz-equilibrated LU factorization in `S`."""
function solve!(x::AbstractVector{Float64}, S::PentaSolver, b::AbstractVector{Float64})
    neqn, nb, mc, np = S.neqn, S.nb, S.mc, S.npass
    dr, dc, y = S.dr, S.dc, S.y
    L2, L1, D, U1, U2, piv = S.L2, S.L1, S.D, S.U1, S.U2, S.piv
    cidx = S.core_idx

    @inbounds for kb in 1:nb
        r0 = (kb - 1) * neqn
        for ic in 1:mc
            i = cidx[ic]
            y[ic, kb] = dr[r0 + i] * b[r0 + i]
        end
    end

    # Forward substitution on mc × mc core
    @inbounds for kb in 1:nb
        _lus_vec!(y, D, piv, kb, mc)
        if kb + 1 <= nb
            for l in 1:mc
                yl = y[l, kb]
                yl == 0.0 && continue
                @simd for i in 1:mc
                    y[i, kb + 1] -= L1[i, l, kb + 1] * yl
                end
            end
        end
        if kb + 2 <= nb
            for l in 1:mc
                yl = y[l, kb]
                yl == 0.0 && continue
                @simd for i in 1:mc
                    y[i, kb + 2] -= L2[i, l, kb + 2] * yl
                end
            end
        end
    end

    # Back substitution + unscale core unknowns x = D_c * y
    @inbounds for kb in nb:-1:1
        if kb + 1 <= nb
            for l in 1:mc
                yl = y[l, kb + 1]
                yl == 0.0 && continue
                @simd for i in 1:mc
                    y[i, kb] -= U1[i, l, kb] * yl
                end
            end
        end
        if kb + 2 <= nb
            for l in 1:mc
                yl = y[l, kb + 2]
                yl == 0.0 && continue
                @simd for i in 1:mc
                    y[i, kb] -= U2[i, l, kb] * yl
                end
            end
        end
        r0 = (kb - 1) * neqn
        for ic in 1:mc
            i = cidx[ic]
            x[r0 + i] = dc[r0 + i] * y[ic, kb]
        end
    end

    # Exact lower-triangular back-solve for decoupled scalar passive equations
    if np > 0
        E_ref = S.E_ref
        pidx  = S.pass_idx
        z     = S.sp_z
        @inbounds for kp in 1:np
            p = pidx[kp]
            for kb in 1:nb
                r0  = (kb - 1) * neqn
                rhs = b[r0 + p]
                for o in -2:2
                    cb = kb + o
                    (1 <= cb <= nb) || continue
                    M  = E_ref[o + 3]
                    c0 = (cb - 1) * neqn
                    for jc in 1:mc
                        c = cidx[jc]
                        mp = M[p, c, kb]
                        mp != 0.0 && (rhs -= mp * x[c0 + c])
                    end
                end
                zk = dr[r0 + p] * rhs
                kb > 1 && (zk -= S.sp_l1[kb, kp] * z[kb - 1])
                kb > 2 && (zk -= S.sp_l2[kb, kp] * z[kb - 2])
                z[kb] = zk / S.sp_d[kb, kp]
            end
            for kb in nb:-1:1
                xk = z[kb]
                kb < nb     && (xk -= S.sp_u1[kb, kp] * z[kb + 1])
                kb < nb - 1 && (xk -= S.sp_u2[kb, kp] * z[kb + 2])
                z[kb] = xk
                r0 = (kb - 1) * neqn
                x[r0 + p] = dc[r0 + p] * xk
            end
        end
    end
    return x
end

export PentaSolver, ruiz!, factorize!, solve!

end # module BlockSolver
