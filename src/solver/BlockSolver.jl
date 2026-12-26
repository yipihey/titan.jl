"""
Zero-global block-pentadiagonal linear solver with two-sided Ruiz equilibration.

Solves `(D_r J_b D_c) y = D_r b`, `x = D_c y` for block-pentadiagonal matrices
`E = (Em2, Em1, E00, Ep1, Ep2)` with arbitrary runtime block size `neqn × neqn`
over `nb` blocks. Reusable across direct solves and right-preconditioned GMRES.
"""
module BlockSolver

using LinearAlgebra
using ..Constants: titan_pfor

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
    # Compact Ruiz scratch buffers for mc × mc Schur core (length neqn * nb) + per-chunk col-max + pivot reciprocals
    dr_c::Vector{Float64}
    dc_c::Vector{Float64}
    inv_d::Vector{Float64}
    cm_tls::Matrix{Float64}
end

function PentaSolver(neqn::Int, nb::Int)
    n = neqn * nb
    empty_E = ntuple(_ -> Array{Float64,3}(undef, 0, 0, 0), 5)
    nt0 = max(Threads.nthreads(), 4)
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
        zeros(neqn),
        zeros(n, nt0),
    )
end

@inline function _ensure_cm_tls!(S::PentaSolver, n::Int, nw::Int)
    if size(S.cm_tls, 1) < n || size(S.cm_tls, 2) < nw
        S.cm_tls = zeros(Float64, max(n, size(S.cm_tls, 1)), max(nw, size(S.cm_tls, 2)))
    end
    return S.cm_tls
end

# Branchless SIMD-vectorizable two-sided scale product for non-negative `av >= 0` with finite positive `(sr, sc)`
@inline function _scale_rc_abs(av::Float64, sr::Float64, sc::Float64)
    s_min = min(sr, sc)
    s_max = max(sr, sc)
    s1 = ifelse(av >= 1.0, s_min, s_max)
    s2 = ifelse(av >= 1.0, s_max, s_min)
    return (av * s1) * s2
end

@inline function _scale_rc(v::Float64, sr::Float64, sc::Float64)
    av = abs(v)
    s_min = min(sr, sc)
    s_max = max(sr, sc)
    s1 = ifelse(av >= 1.0, s_min, s_max)
    s2 = ifelse(av >= 1.0, s_max, s_min)
    return ifelse(v == 0.0, 0.0, (v * s1) * s2)
end

function _ruiz_pfor_sweep!(rm::Vector{Float64}, cm_tls::Matrix{Float64},
                           dr::Vector{Float64}, dc::Vector{Float64},
                           E::NTuple{5,Array{Float64,3}}, neqn::Int, nb::Int, nw::Int)
    titan_pfor(nw) do w
        kb1  = ((w - 1) * nb) ÷ nw + 1
        kb2  = (w * nb) ÷ nw
        r_lo = (kb1 - 1) * neqn + 1
        r_hi = kb2 * neqn
        cb1  = max(1, kb1 - 2)
        cb2  = min(nb, kb2 + 2)
        c_lo = (cb1 - 1) * neqn + 1
        c_hi = cb2 * neqn
        @inbounds @simd for r in r_lo:r_hi
            rm[r] = 0.0
        end
        @inbounds @simd for c in c_lo:c_hi
            cm_tls[c, w] = 0.0
        end
        @inbounds for b_idx in 1:5
            o    = b_idx - 3
            M    = E[b_idx]
            k_lo = max(kb1, max(1, 1 - o))
            k_hi = min(kb2, min(nb, nb - o))
            for kb in k_lo:k_hi
                cb = kb + o
                r0 = (kb - 1) * neqn
                c0 = (cb - 1) * neqn
                for j in 1:neqn
                    c   = c0 + j
                    dcj = dc[c]
                    cmx = cm_tls[c, w]
                    @simd for i in 1:neqn
                        r = r0 + i
                        v = M[i, j, kb]
                        a = ifelse(isfinite(v), _scale_rc_abs(abs(v), dr[r], dcj), 0.0)
                        rm[r] = ifelse(a > rm[r], a, rm[r])
                        cmx   = ifelse(a > cmx, a, cmx)
                    end
                    cm_tls[c, w] = cmx
                end
            end
        end
    end
    return nothing
end

"""Two-sided Ruiz equilibration: `dr`, `dc` make row/col max-norms of `D_r J_b D_c` approach 1."""
function ruiz!(S::PentaSolver, E::NTuple{5,Array{Float64,3}};
               sweeps::Int = 15, tol::Float64 = 1e-3, warm::Bool = false)
    neqn, nb = S.neqn, S.nb
    n = neqn * nb
    dr, dc, rm, cm = S.dr, S.dc, S.rm, S.cm
    if warm
        @inbounds @simd for r in 1:n
            dr[r] = ifelse(isfinite(dr[r]) && dr[r] > 0.0, dr[r], 1.0)
            dc[r] = ifelse(isfinite(dc[r]) && dc[r] > 0.0, dc[r], 1.0)
        end
    else
        fill!(dr, 1.0)
        fill!(dc, 1.0)
    end
    nw = (Threads.nthreads() > 1 && nb >= 32) ? min(Threads.nthreads(), 8, cld(nb, 16)) : 1
    cm_tls = nw > 1 ? _ensure_cm_tls!(S, n, nw) : S.cm_tls
    used = 0
    for sw in 1:sweeps
        if nw == 1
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
                            a = ifelse(isfinite(v), _scale_rc_abs(abs(v), dr[r], dcj), 0.0)
                            rm[r] = ifelse(a > rm[r], a, rm[r])
                            cmx   = ifelse(a > cmx, a, cmx)
                        end
                        cm[c] = cmx
                    end
                end
            end
        else
            _ruiz_pfor_sweep!(rm, cm_tls, dr, dc, E, neqn, nb, nw)
            fill!(cm, 0.0)
            @inbounds for w in 1:nw
                kb1  = ((w - 1) * nb) ÷ nw + 1
                kb2  = (w * nb) ÷ nw
                c_lo = (max(1, kb1 - 2) - 1) * neqn + 1
                c_hi = min(nb, kb2 + 2) * neqn
                @simd for c in c_lo:c_hi
                    cw = cm_tls[c, w]
                    cm[c] = ifelse(cw > cm[c], cw, cm[c])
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

# Solve L U X = X in place for m × m block X[:, :, kb], skipping empty off-diagonal columns
@inline function _lus_mat!(X::Array{Float64,3}, A::Array{Float64,3}, inv_d::Vector{Float64},
                           piv::Matrix{Int}, kb::Int, m::Int)
    @inbounds for c in 1:m
        nz_col = false
        for i in 1:m
            if X[i, c, kb] != 0.0
                nz_col = true
                break
            end
        end
        nz_col || continue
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
            xj = X[j, c, kb]
            xj == 0.0 && continue
            xj *= inv_d[j]
            X[j, c, kb] = xj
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
            yj = y[j, kb]
            yj == 0.0 && continue
            yj /= A[j, j, kb]
            y[j, kb] = yj
            @simd for i in 1:(j - 1)
                y[i, kb] -= A[i, j, kb] * yj
            end
        end
    end
    return nothing
end

function _ruiz_core_pfor_sweep!(rm::Vector{Float64}, cm_tls::Matrix{Float64},
                                drc::Vector{Float64}, dcc::Vector{Float64},
                                bands::NTuple{5,Array{Float64,3}}, mc::Int, nb::Int, nw::Int)
    titan_pfor(nw) do w
        kb1  = ((w - 1) * nb) ÷ nw + 1
        kb2  = (w * nb) ÷ nw
        r_lo = (kb1 - 1) * mc + 1
        r_hi = kb2 * mc
        cb1  = max(1, kb1 - 2)
        cb2  = min(nb, kb2 + 2)
        c_lo = (cb1 - 1) * mc + 1
        c_hi = cb2 * mc
        @inbounds @simd for r in r_lo:r_hi
            rm[r] = 0.0
        end
        @inbounds @simd for c in c_lo:c_hi
            cm_tls[c, w] = 0.0
        end
        @inbounds for b_idx in 1:5
            o    = b_idx - 3
            M    = bands[b_idx]
            k_lo = max(kb1, max(1, 1 - o))
            k_hi = min(kb2, min(nb, nb - o))
            for kb in k_lo:k_hi
                cb  = kb + o
                r0  = (kb - 1) * mc
                c0  = (cb - 1) * mc
                for jc in 1:mc
                    c   = c0 + jc
                    dcj = dcc[c]
                    cmx = cm_tls[c, w]
                    @simd for ic in 1:mc
                        r = r0 + ic
                        a = _scale_rc_abs(abs(M[ic, jc, kb]), drc[r], dcj)
                        rm[r] = ifelse(a > rm[r], a, rm[r])
                        cmx   = ifelse(a > cmx, a, cmx)
                    end
                    cm_tls[c, w] = cmx
                end
            end
        end
    end
    return nothing
end

# Fast contiguous SIMD Ruiz equilibration on packed mc × mc core blocks (L2, L1, D, U1, U2)
function _ruiz_core!(S::PentaSolver, mc::Int; sweeps::Int = 15, tol::Float64 = 1e-3, warm::Bool = false)
    nb = S.nb
    nc = mc * nb
    drc, dcc, rm, cm = S.dr_c, S.dc_c, S.rm, S.cm
    if warm
        @inbounds @simd for i in 1:nc
            drc[i] = ifelse(isfinite(drc[i]) && drc[i] > 0.0, drc[i], 1.0)
            dcc[i] = ifelse(isfinite(dcc[i]) && dcc[i] > 0.0, dcc[i], 1.0)
        end
    else
        @inbounds @simd for i in 1:nc
            drc[i] = 1.0
            dcc[i] = 1.0
        end
    end
    nw = (Threads.nthreads() > 1 && nb >= 32) ? min(Threads.nthreads(), 8, cld(nb, 16)) : 1
    cm_tls = nw > 1 ? _ensure_cm_tls!(S, nc, nw) : S.cm_tls
    bands = (S.L2, S.L1, S.D, S.U1, S.U2)
    for _ in 1:sweeps
        if nw == 1
            @inbounds @simd for i in 1:nc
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
                            a = _scale_rc_abs(abs(M[ic, jc, kb]), drc[r], dcj)
                            rm[r] = ifelse(a > rm[r], a, rm[r])
                            cmx   = ifelse(a > cmx, a, cmx)
                        end
                        cm[c] = cmx
                    end
                end
            end
        else
            _ruiz_core_pfor_sweep!(rm, cm_tls, drc, dcc, bands, mc, nb, nw)
            @inbounds @simd for i in 1:nc
                cm[i] = 0.0
            end
            @inbounds for w in 1:nw
                kb1  = ((w - 1) * nb) ÷ nw + 1
                kb2  = (w * nb) ÷ nw
                c_lo = (max(1, kb1 - 2) - 1) * mc + 1
                c_hi = min(nb, kb2 + 2) * mc
                @simd for c in c_lo:c_hi
                    cw = cm_tls[c, w]
                    cm[c] = ifelse(cw > cm[c], cw, cm[c])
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

function _pack_schur_blocks!(L2::Array{Float64,3}, L1::Array{Float64,3}, D::Array{Float64,3},
                             U1::Array{Float64,3}, U2::Array{Float64,3},
                             drc::Vector{Float64}, dcc::Vector{Float64},
                             dr::Vector{Float64}, dc::Vector{Float64},
                             E::NTuple{5,Array{Float64,3}}, cidx::Vector{Int},
                             neqn::Int, nb::Int, mc::Int, nw::Int, warm::Bool)::Bool
    em2, em1, e00, ep1, ep2 = E
    bad_fin = Threads.Atomic{Bool}(false)
    titan_pfor(nw) do w
        kb1 = ((w - 1) * nb) ÷ nw + 1
        kb2 = (w * nb) ÷ nw
        local_bad = false
        @inbounds for kb in kb1:kb2
            if warm
                r0  = (kb - 1) * neqn
                rc0 = (kb - 1) * mc
                for ic in 1:mc
                    i = cidx[ic]
                    drc[rc0 + ic] = dr[r0 + i]
                    dcc[rc0 + ic] = dc[r0 + i]
                end
            end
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
                        local_bad = true
                        break
                    end
                    L2[ic, jc, kb] = v_m2
                    L1[ic, jc, kb] = v_m1
                    D[ic, jc, kb]  = v_0
                    U1[ic, jc, kb] = v_p1
                    U2[ic, jc, kb] = v_p2
                end
                local_bad && break
            end
            local_bad && break
        end
        local_bad && (bad_fin[] = true)
    end
    return !bad_fin[]
end

function _scale_schur_blocks!(L2::Array{Float64,3}, L1::Array{Float64,3}, D::Array{Float64,3},
                              U1::Array{Float64,3}, U2::Array{Float64,3},
                              dr::Vector{Float64}, dc::Vector{Float64},
                              drc::Vector{Float64}, dcc::Vector{Float64},
                              cidx::Vector{Int}, neqn::Int, nb::Int, mc::Int, nw::Int)
    titan_pfor(nw) do w
        kb1 = ((w - 1) * nb) ÷ nw + 1
        kb2 = (w * nb) ÷ nw
        @inbounds for kb in kb1:kb2
            r0  = (kb - 1) * neqn
            rc0 = (kb - 1) * mc
            for ic in 1:mc
                i = cidx[ic]
                dr[r0 + i] = drc[rc0 + ic]
                dc[r0 + i] = dcc[rc0 + ic]
            end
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
    end
    return nothing
end

function _scale_full_blocks!(L2::Array{Float64,3}, L1::Array{Float64,3}, D::Array{Float64,3},
                             U1::Array{Float64,3}, U2::Array{Float64,3},
                             dr::Vector{Float64}, dc::Vector{Float64},
                             E::NTuple{5,Array{Float64,3}}, neqn::Int, nb::Int, nw::Int)
    em2, em1, e00, ep1, ep2 = E
    titan_pfor(nw) do w
        kb1 = ((w - 1) * nb) ÷ nw + 1
        kb2 = (w * nb) ÷ nw
        @inbounds for kb in kb1:kb2
            r0 = (kb - 1) * neqn
            for j in 1:neqn
                dc_m2 = kb > 2      ? dc[(kb - 3) * neqn + j] : 0.0
                dc_m1 = kb > 1      ? dc[(kb - 2) * neqn + j] : 0.0
                dc_0  =               dc[(kb - 1) * neqn + j]
                dc_p1 = kb < nb     ? dc[kb * neqn + j]       : 0.0
                dc_p2 = kb < nb - 1 ? dc[(kb + 1) * neqn + j] : 0.0
                @simd for i in 1:neqn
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
    return nothing
end

function _elim_penta_blocks!(D::Array{Float64,3}, L1::Array{Float64,3}, L2::Array{Float64,3},
                             U1::Array{Float64,3}, U2::Array{Float64,3},
                             piv::Matrix{Int}, inv_d::Vector{Float64},
                             nb::Int, mc::Int, mn_init::Float64)::Float64
    mn = mn_init
    @inbounds for kb in 1:nb
        mp = _lu_block!(D, piv, kb, mc)
        mn = min(mn, mp)
        if mp == 0.0 || !isfinite(mp)
            return 0.0
        end
        @simd for j in 1:mc
            inv_d[j] = inv(D[j, j, kb])
        end
        kb < nb     && _lus_mat!(U1, D, inv_d, piv, kb, mc)
        kb < nb - 1 && _lus_mat!(U2, D, inv_d, piv, kb, mc)

        if kb + 1 <= nb
            has_u2_1 = kb + 1 < nb
            for l in 1:mc
                i_lo = 0
                i_hi = 0
                for i in 1:mc
                    if L1[i, l, kb + 1] != 0.0
                        i_lo == 0 && (i_lo = i)
                        i_hi = i
                    end
                end
                i_lo == 0 && continue
                for c in 1:mc
                    u1 = U1[l, c, kb]
                    if u1 != 0.0
                        @simd for i in i_lo:i_hi
                            D[i, c, kb + 1] -= L1[i, l, kb + 1] * u1
                        end
                    end
                    if has_u2_1
                        u2 = U2[l, c, kb]
                        if u2 != 0.0
                            @simd for i in i_lo:i_hi
                                U1[i, c, kb + 1] -= L1[i, l, kb + 1] * u2
                            end
                        end
                    end
                end
            end
        end

        if kb + 2 <= nb
            for l in 1:mc
                i_lo = 0
                i_hi = 0
                for i in 1:mc
                    if L2[i, l, kb + 2] != 0.0
                        i_lo == 0 && (i_lo = i)
                        i_hi = i
                    end
                end
                i_lo == 0 && continue
                for c in 1:mc
                    u1 = U1[l, c, kb]
                    if u1 != 0.0
                        @simd for i in i_lo:i_hi
                            L1[i, c, kb + 2] -= L2[i, l, kb + 2] * u1
                        end
                    end
                    u2 = U2[l, c, kb]
                    if u2 != 0.0
                        @simd for i in i_lo:i_hi
                            D[i, c, kb + 2] -= L2[i, l, kb + 2] * u2
                        end
                    end
                end
            end
        end
    end
    return mn
end

"""Equilibrate and block-LU factorize `E = (Em2, Em1, E00, Ep1, Ep2)`. Returns `ok::Bool`."""
function factorize!(S::PentaSolver, E::NTuple{5,Array{Float64,3}};
                    precond::Bool = false, warm::Bool = false,
                    fmask::Union{Nothing,AbstractVector{Bool}} = nothing)
    neqn, nb = S.neqn, S.nb
    em2, em1, e00, ep1, ep2 = E
    dr, dc = S.dr, S.dc
    L2, L1, D, U1, U2, piv = S.L2, S.L1, S.D, S.U1, S.U2, S.piv
    S.E_ref = E

    if warm && fmask !== nothing && length(fmask) == neqn * nb
        @inbounds for idx in 1:(neqn * nb)
            if fmask[idx]
                dr[idx] = 1.0
                dc[idx] = 1.0
            end
        end
    end

    # Detect decoupled lower-triangular scalar columns `p` (`E[i, p, kb] == 0` for all `i != p`, all `kb, o`,
    # or `<= 5e-8` dimensionless row-relative & loop-gain coupling in right-preconditioner mode `precond == true`).
    # Check `o = 0` (`E[3]`) first so coupled core columns exit on `kb = 1` immediately.
    mc = 0
    np = 0
    resize!(S.core_idx, neqn)
    resize!(S.pass_idx, neqn)
    @inbounds for j in 1:neqn
        is_pass = true
        col_rel_max = 0.0
        for o_idx in (3, 2, 4, 1, 5)
            o = o_idx - 3
            M = E[o_idx]
            kb_lo = max(1, 1 - o)
            kb_hi = min(nb, nb - o)
            for kb in kb_lo:kb_hi
                for i in 1:neqn
                    i == j && continue
                    v = M[i, j, kb]
                    v == 0.0 && continue
                    if !precond
                        is_pass = false
                        break
                    end
                    d_ii = abs(e00[i, i, kb])
                    if !(isfinite(v) && isfinite(d_ii) && d_ii > 0.0) || abs(v) > 5.0e-8 * d_ii
                        is_pass = false
                        break
                    end
                    rel = abs(v) / d_ii
                    rel > col_rel_max && (col_rel_max = rel)
                end
                is_pass || break
            end
            is_pass || break
        end
        if is_pass && precond && col_rel_max > 0.0
            row_j_gain = 1.0
            for o_idx in (3, 2, 4, 1, 5)
                o = o_idx - 3
                M = E[o_idx]
                kb_lo = max(1, 1 - o)
                kb_hi = min(nb, nb - o)
                for kb in kb_lo:kb_hi
                    d_jj = abs(e00[j, j, kb])
                    if !(isfinite(d_jj) && d_jj > 0.0)
                        is_pass = false
                        break
                    end
                    inv_djj = 1.0 / d_jj
                    for c in 1:neqn
                        c == j && continue
                        vc = M[j, c, kb]
                        vc == 0.0 && continue
                        if !isfinite(vc)
                            is_pass = false
                            break
                        end
                        rg = abs(vc) * inv_djj
                        rg > row_j_gain && (row_j_gain = rg)
                    end
                    if !is_pass || col_rel_max * row_j_gain > 5.0e-7
                        is_pass = false
                        break
                    end
                end
                is_pass || break
            end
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
                inv_dk = 1.0 / dk
                u1k = kb < nb     ? S.sp_u1[kb, kp] * inv_dk : 0.0
                u2k = kb < nb - 1 ? S.sp_u2[kb, kp] * inv_dk : 0.0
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

    nw = (Threads.nthreads() > 1 && nb >= 32) ? min(Threads.nthreads(), 8, cld(nb, 16)) : 1
    if use_schur
        S.mc = mc
        S.npass = np
        if !_pack_schur_blocks!(L2, L1, D, U1, U2, S.dr_c, S.dc_c, dr, dc, E, S.core_idx, neqn, nb, mc, nw, warm)
            S.minpiv = 0.0
            return false
        end
        _ruiz_core!(S, mc; warm = warm)
        _scale_schur_blocks!(L2, L1, D, U1, U2, dr, dc, S.dr_c, S.dc_c, S.core_idx, neqn, nb, mc, nw)
    else
        mc = neqn
        np = 0
        @inbounds for i in 1:neqn
            S.core_idx[i] = i
        end
        mn_pass = Inf
        S.mc = mc
        S.npass = 0
        ruiz!(S, E; warm = warm)
        _scale_full_blocks!(L2, L1, D, U1, U2, dr, dc, E, neqn, nb, nw)
    end

    inv_d = S.inv_d
    length(inv_d) < mc && resize!(inv_d, mc)
    mn = _elim_penta_blocks!(D, L1, L2, U1, U2, piv, inv_d, nb, mc, mn_pass)
    if mn == 0.0 || !isfinite(mn)
        S.minpiv = 0.0
        return false
    end
    S.minpiv = mn
    return true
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
