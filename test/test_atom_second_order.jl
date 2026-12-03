# Second-order AD through the CR atom (`solve_atom_qss` / `solve_cr_triplet`).
# The atom solve is generic over nested `ForwardDiff.Dual{T1,Dual{T2,Float64,M},C}`: the implicit-function-theorem layer of the
# excited-state M-matrix solve is applied recursively (value matrix factorised once), the temperature-only blocks carry a
# jet of the nesting depth (f, f', f''), and the caches are keyed by (jet type, bits of the primal).
# Checks, on 6 states (ng = 0 and 6; neutral, partially ionized, ionized; with and without Lyman column):
#   (a) the nested-Dual second derivatives agree with central finite differences of the first-order AD Jacobian;
#   (b) mixed second partials are symmetric, d2f/dadb = d2f/dbda (exact up to rounding);
#   (c) [self-consistency] the generic Dual-valued IFT routine reproduces the single-level IFT routine bit for bit;
#   (d) caches: Float64 / Dual / nested-Dual calls interleaved in any order give identical results (no cross-type serving).
# Run standalone:  julia -t 2 --project=. test/test_atom_second_order.jl
using Test
using ForwardDiff
using Titan
using Titan.Constants
using Titan.ModelAtom

const _SO_EDGES = collect(DEFAULT_MG6_EDGES_EV)

# name => state; inputs x = (T, ne, nH, nHp, nHe, nHep, nHepp, nc, dr)
const _SO_STATES = (
    (; name = "ng=6 neutral, Lyman column", ng = 6, x = [3.0e3, 1.1e3, 9.9e4, 1.0e3, 7.0e3, 5.0e2, 1.0, 1.2e5, 1.0e12], dmu = (0.02, -0.01, 0.03)),
    (; name = "ng=6 partially ionized, Lyman column", ng = 6, x = [1.0e4, 5.0e7, 5.0e7, 5.0e7, 6.0e6, 5.0e6, 1.0e4, 1.2e8, 1.0e9], dmu = (0.0, 0.0, 0.0)),
    (; name = "ng=6 ionized, no column", ng = 6, x = [1.0e5, 2.0e9, 1.0e7, 1.0e9, 1.0e4, 2.0e7, 8.0e7, 2.1e9, 0.0], dmu = (0.05, 0.04, -0.02)),
    (; name = "ng=0 partially ionized, Lyman column", ng = 0, x = [1.2e4, 1.0e10, 1.0e10, 1.0e10, 2.0e9, 1.0e9, 1.0e8, 3.5e10, 1.0e6], dmu = (0.1, 0.1, 0.1)),
    (; name = "ng=0 neutral, no column", ng = 0, x = [5.0e3, 1.0e4, 1.0e9, 1.0e4, 1.0e8, 1.0e3, 1.0, 1.0e9, 0.0], dmu = (0.0, 0.0, 0.0)),
    (; name = "ng=6 ionized, Lyman column", ng = 6, x = [2.0e4, 4.0e8, 1.0e8, 4.0e8, 1.0e7, 3.0e7, 6.0e6, 5.2e8, 5.0e8], dmu = (0.01, 0.02, -0.01)),
)

_so_eg(s) = s.ng == 0 ? Float64[] : [1.0e-3 * A_RAD * s.x[1]^4 * f for f in (0.30, 0.10, 0.05, 0.02, 0.01, 0.004)]

# representative outputs: n_e source S_eff*n - alpha*ni (net_ion), S_eff, effective recombination, cooling Λ_bb, Λ_rec, level
# populations (ground and top), excitation energy and the Potekhin pressure, for H I, He I and He II
function _so_outputs(r)
    o = eltype(r.H.n_lev)[]
    for at in (r.H, r.He1, r.He2)
        push!(o, at.net_ion, at.S_eff, at.α_eff_ne, at.Λ_bb_tot, at.Λ_rec, at.n_lev[1], at.n_lev[2], at.n_lev[end],
              at.E_exc, at.P_ub, at.n_tail)
        ng = length(at.Λ_bb_g)
        ng > 0 && push!(o, sum(at.α_bf_net_g))
    end
    return o
end

# f(x): vector of outputs, any Real element type
function _so_f(s)
    return function (x::AbstractVector{S}) where {S}
        r = solve_cr_triplet(x[1], x[2], x[3], x[4], x[5], x[6], x[7], _so_eg(s), s.ng, s.ng == 0 ? Float64[] : _SO_EDGES;
                             dr = x[9], nc = x[8], dmu_H = convert(S, s.dmu[1]), dmu_He1 = convert(S, s.dmu[2]),
                             dmu_He2 = convert(S, s.dmu[3]))
        return _so_outputs(r)
    end
end

# scaled variables: x_i = x0_i (1 + y_i)  so the derivatives are logarithmic and well scaled
function _so_scaled(s)
    f = _so_f(s)
    x0 = s.x
    act = [i for i in 1:9 if x0[i] != 0.0]                  # dr = 0 states keep dr fixed
    g(y::AbstractVector{S}) where {S} = (x = Vector{S}(undef, 9);
        for i in 1:9; x[i] = convert(S, x0[i]); end; for (k, i) in enumerate(act); x[i] = x0[i] * (one(S) + y[k]); end; f(x))
    return g, length(act)
end

_so_jac(g, y) = ForwardDiff.jacobian(g, y)
function _so_hess(g, y)
    n = length(y)
    J2 = ForwardDiff.jacobian(yy -> vec(ForwardDiff.jacobian(g, yy)), y)       # (nout*n) x n:  [o + nout (a-1), b] = d2 f_o / dy_b dy_a
    nout = size(J2, 1) ÷ n
    return reshape(J2, nout, n, n), nout                                       # H[o, a, b]
end

@testset "ModelAtom: second-order AD (nested Dual)" begin
    for s in _SO_STATES
        @testset "$(s.name)" begin
            g, n = _so_scaled(s)
            y0 = zeros(n)
            H, nout = _so_hess(g, y0)
            J0 = _so_jac(g, y0)
            @test all(isfinite, H)
            # (b) symmetry of mixed second partials
            for o in 1:nout, a in 1:n, b in (a + 1):n
                sc = max(abs(H[o, a, b]), abs(H[o, b, a]), 1e-300)
                @test abs(H[o, a, b] - H[o, b, a]) <= 1e-9 * sc + 1e-12 * maximum(abs, H[o, :, :])
            end
            # (a) 4th-order central FD of the first-order AD Jacobian (inputs are scaled: y = relative change).  FD error is
            # truncation O(h^4) at large h and round-off ~ eps/h at small h, so an entry is accepted when it agrees to 1e-7
            # (relative, plus 1e-9 of the row-block scale) at ANY of three steps; a wrong second derivative fails at all of them.
            hs = (1.0e-3, 3.0e-4, 1.0e-4)
            ok = trues(nout, n, n)
            for h in hs
                agree = falses(nout, n, n)
                for b in 1:n
                    e = zeros(n); e[b] = h
                    fd = (8 .* (_so_jac(g, e) .- _so_jac(g, -e)) .- (_so_jac(g, 2e) .- _so_jac(g, -2e))) ./ (12h)
                    for o in 1:nout, a in 1:n
                        sc = maximum(abs, H[o, :, :]) + maximum(abs, J0[o, :])
                        agree[o, a, b] = abs(H[o, a, b] - fd[o, a]) <= 1e-7 * max(abs(H[o, a, b]), abs(fd[o, a])) + 1e-9 * sc
                    end
                end
                if h == hs[1]; ok .= agree; else; ok .|= agree; end
            end
            nbad = count(!, ok)
            @test nbad == 0
        end
    end

    @testset "generic Dual-valued IFT == single-level IFT, bit for bit" begin
        D = ForwardDiff.Dual{Nothing,Float64,3}
        m = 7
        A = Matrix{D}(undef, m, m); B = Matrix{D}(undef, m, 2)
        for j in 1:m, i in 1:m
            A[i, j] = D((i == j ? 5.0 + i : -0.3 / (1 + abs(i - j))), ForwardDiff.Partials{3,Float64}(ntuple(c -> 0.01 * sin(i + 2j + c), 3)))
        end
        for k in 1:2, i in 1:m
            B[i, k] = D(1.0 + i * k, ForwardDiff.Partials{3,Float64}(ntuple(c -> 0.1 * cos(i * k + c), 3)))
        end
        U1 = ModelAtom._solve_mmat_ift(A, B)
        F = ModelAtom._ift_factor(A)
        U2 = ModelAtom._ift_solve(F, B)
        @test all(reinterpret(UInt64, [ForwardDiff.value(u) for u in U1]) .== reinterpret(UInt64, [ForwardDiff.value(u) for u in U2]))
        @test all(i -> reinterpret(UInt64, collect(ForwardDiff.partials(U1[i]).values)) == reinterpret(UInt64, collect(ForwardDiff.partials(U2[i]).values)), eachindex(U1))
    end

    @testset "caches keyed by exact type and primal: interleaved Float64 / Dual / nested calls agree" begin
        s = _SO_STATES[2]
        f = _so_f(s)
        x = copy(s.x)
        d1(x) = ForwardDiff.jacobian(f, x)
        d2(x) = ForwardDiff.jacobian(xx -> vec(ForwardDiff.jacobian(f, xx)), x)
        a64 = f(x); a1 = d1(x); a2 = d2(x)                  # first (cold) calls
        b2 = d2(x); b1 = d1(x); b64 = f(x)                  # reversed order (warm caches of all three types)
        @test a64 == b64 && a1 == b1 && a2 == b2
        # a different T must not be served the block of x[1]
        x2 = copy(x); x2[1] *= 1.0000001
        c64 = f(x2)
        @test c64 != a64
        @test f(x) == a64
    end
end
