# Explicit Cassisi (2007) conduction table edges (v2-prod-vef2): zero below, typed trial failure above, bit-identical inside.
#   E1 below the table (log rho < -6 or log T < 3): kappa_cond = Inf (zero conductivity), Float64 and Dual
#   E2 above the table (log T > 10 or log rho > 11.5): EOSConvergenceError (typed trial rejection), Float64 and Dual; no clamp
#   E3 inside: bit-identical to the former clamped implementation
#   E4 face flux: exactly zero (no 0/0, finite exactly-zero Dual partials) with one/both zones below the edges; AD = FD inside
#   E5 diagnostic function (no effect on the solve)
#   E6 nkcheck (FD J.v, 1e-6) on a state with zones on both sides of log rho = -6 (away from the edge)
using Test
using ForwardDiff
using Random
using Titan
using Titan.Constants
using Titan.Config
using Titan.State
using Titan.FreeEnergyEOS
using Titan.MultigroupRad
using Titan.HighTOpacity
using Titan.Residuals
using Titan.NewtonKrylov
using Titan.PrimordialNet: I_HP

include(joinpath(@__DIR__, "_nkcheck_av.jl"))

# Reference: the former clamping implementation (v2-prod-int), used only to prove bit-identity inside the table.
function _old_log_K(M::Matrix{Float64}, lρ, lT)
    n, m = size(M)
    x = clamp((lT - HighTOpacity.CT0) / HighTOpacity.CD + 1.0, 1.0, m - 1e-9)
    y = (lρ - HighTOpacity.CRHO0) / HighTOpacity.CD + 1.0
    top = n - 1e-9
    if y > top
        return HighTOpacity._cr_cond(M, x, top) + (HighTOpacity._cr_cond(M, x, top) - HighTOpacity._cr_cond(M, x, top - 1.0)) * (y - top)
    end
    return HighTOpacity._cr_cond(M, x, max(y, one(y)))
end
function _old_kappa_cond(ρ, T, X, Y_he, z2y, tab)
    lT = log10(T); lρ = log10(ρ)
    iKH  = 10.0^(-_old_log_K(tab.lKH,  lρ, lT))
    iKHe = 10.0^(-_old_log_K(tab.lKHe, lρ, lT))
    z_rem = max(z2y - X - Y_he, zero(z2y))
    iK = X * iKH + (Y_he + 0.5 * z_rem) * iKHe
    return 16.0 * SIGMA_SB * T^3 * iK / (3.0 * ρ)
end

@testset "Cassisi conduction table edges" begin
    X, Y = 0.75, 0.25
    tab = load_stellar_table()
    kc(ρ, T) = kappa_cond_comp(ρ, T, X, Y, 1.0)

    @testset "E1 below the table: zero conductivity" begin
        for (ρ, T) in ((1e-6 * 0.999, 1e5), (1e-9, 1e6), (1.0, 999.0), (1e-9, 100.0), (1e-12, 1.0))
            @test kc(ρ, T) == Inf
        end
        d = ForwardDiff.Dual(1e-8, 1.0, 0.0)
        k = kc(d, 1e5)
        @test k isa ForwardDiff.Dual && ForwardDiff.value(k) == Inf && all(iszero, ForwardDiff.partials(k))
        @test inv_kappa_cond(k) == 0 && all(iszero, ForwardDiff.partials(inv_kappa_cond(k)))
        @test inv_kappa_cond(2.0) == 0.5
        @test isfinite(kc(1e-6, 1e3))             # the edges themselves are inside
    end

    @testset "E2 above the table: typed trial failure" begin
        for (ρ, T) in ((1.0, 1.0001e10), (1.0, 1e12), (10.0^11.5 * 1.001, 1e6), (1e12, 1e6),
                       (1e-9, 1e11), (1e12, 100.0))     # above in one coordinate, below in the other: still a rejection
            @test_throws EOSConvergenceError kc(ρ, T)
        end
        d = ForwardDiff.Dual(1e12, 1.0, 0.0)
        @test_throws EOSConvergenceError kc(d, 1e6)
        e = try kc(1.0, 3e10); nothing catch err; err end
        @test e isa EOSConvergenceError && e.T == 3e10 && occursin("above the Cassisi table", e.site)
        @test isfinite(kc(1.0, 1e10)) && isfinite(kc(10.0^11.5 * 0.999, 1e6))
    end

    @testset "E3 inside: bit-identical to the former clamped implementation" begin
        rng = MersenneTwister(20261204)
        pts = [(10.0^(-6.0 + 17.4 * rand(rng)), 10.0^(3.0 + 7.0 * rand(rng))) for _ in 1:4000]
        append!(pts, [(1e-6, 1e5), (1e-6, 1e3), (1.0, 1e3), (1e-6, 1e10), (1.0, 1e10), (1e11, 1e10), (1e-6, 1e3 * (1 + 1e-12))])
        nbad = 0
        for (ρ, T) in pts, (z2y, X2, Y2) in ((1.0, 0.75, 0.25), (3.0, 0.1, 0.2), (0.0, 0.0, 0.0))
            a = kappa_cond_comp(ρ, T, X2, Y2, z2y); b = _old_kappa_cond(ρ, T, X2, Y2, z2y, tab)
            nbad += !(a === b)
        end
        @test nbad == 0
        # Dual values and partials identical too
        f(v, old) = old ? _old_kappa_cond(v[1], v[2], X, Y, 1.0, tab) : kappa_cond_comp(v[1], v[2], X, Y, 1.0)
        for (ρ, T) in pts[1:200]
            @test ForwardDiff.gradient(v -> f(v, false), [ρ, T]) == ForwardDiff.gradient(v -> f(v, true), [ρ, T])
        end
    end

    @testset "E4 face flux: zero below the edges, AD = FD inside" begin
        A = 1e20; dm = 1e30
        flux(ρm, Tm, ρp, Tp) = electron_conduction_flux(Tm, Tp, kc(ρm, Tm), kc(ρp, Tp), dm, dm, A)
        # Float64: exact zeros, never NaN
        for (ρm, Tm, ρp, Tp) in ((1e-8, 1e5, 1.0, 2e5), (1.0, 1e5, 1e-8, 2e5), (1e-8, 1e5, 1e-9, 2e5),
                                 (1.0, 500.0, 1.0, 2e5), (1.0, 1e5, 1.0, 500.0), (1.0, 500.0, 1.0, 800.0), (1e-8, 5e5, 1e-8, 9e5))
            F = flux(ρm, Tm, ρp, Tp)
            @test F == 0.0
            g = ForwardDiff.gradient(v -> flux(v[1], v[2], v[3], v[4]), [ρm, Tm, ρp, Tp])
            @test all(iszero, g)
        end
        # nested Duals
        h(x) = ForwardDiff.derivative(y -> flux(1e-8, y, 1.0, 2e5 * x), 1e5)
        @test ForwardDiff.derivative(h, 1.0) == 0.0
        # both inside: nonzero, AD = FD
        v0 = [1e-3, 1e5, 2e-3, 3e5]
        @test flux(v0...) != 0
        g = ForwardDiff.gradient(v -> flux(v[1], v[2], v[3], v[4]), v0)
        for i in 1:4
            h = 1e-6 * v0[i]; vp = copy(v0); vm = copy(v0); vp[i] += h; vm[i] -= h
            fd = (flux(vp...) - flux(vm...)) / (2h)
            @test isapprox(g[i], fd; rtol = 1e-6)
        end
    end

    # ---- shared planar slab with zones on both sides of log rho = -6 ----------------------------------------
    function _edge_state(; av = 1.0, kin = :none)
        cfg = TitanConfig(mesh = MeshConfig(geometry = :planar, mode = :lagrangian, regular_centre = false),
            hydro = HydroConfig(gravity = :none, cq2 = av), radiation = RadiationConfig(enabled = false),
            microphysics = MicrophysicsConfig(eos = :ideal, gamma_ideal = 5 / 3, opacity = :stellar_z0, kinetics = kin,
                include_deuterium = false, include_h2_ali = false, include_nucnet = false, include_neutrinos = false),
            convection = ConvectionConfig(enabled = false))
        nz = 12; st = SimState(nz, cfg)
        st.r .= collect(range(0.0, 1e10; length = nz + 1))
        # zones 1..6: log rho ~ -5.5 (inside), zones 7..12: log rho ~ -6.5 (below); never within 0.3 dex of the edge
        st.rho .= [(k <= 6 ? 10.0^-5.5 : 10.0^-6.5) * (1 + 0.1 * cos(k)) for k in 1:nz]
        st.T .= [3e6 * (1 + 0.2 * sin(k)) for k in 1:nz]
        st.u .= [0.0; [1e3 * sin(j) for j in 2:nz]; 0.0]
        st.m .= [0.0; cumsum(st.rho .* diff(st.r))]
        return cfg, st
    end

    @testset "E4b slab residual: zero conduction through faces next to below-edge zones" begin
        cfg, st = _edge_state(av = 0.0)
        st.u .= 0.0
        bc = BoundarySpec(inner_kind = :wall, outer_kind = :wall)
        old = build_old_stage(st, cfg); sc = compute_scales(st, cfg); Lay = EqLayout(cfg)
        n = Lay.neqn * (st.nz + 1); R = zeros(n)
        residual!(R, zeros(n), st, old, sc, cfg, bc, Lay, 1e3, 1.0)
        @test all(isfinite, R)
        dm = st.rho .* diff(st.r)
        κc = [kc(st.rho[k], st.T[k]) for k in 1:st.nz]
        @test all(isfinite, κc[1:6]) && all(==(Inf), κc[7:12])
        F = zeros(st.nz + 1)
        for j in 2:6
            F[j] = -(4 * SIGMA_SB / 3) * (st.T[j]^4 - st.T[j - 1]^4) / (0.5 * (κc[j - 1] * dm[j - 1] + κc[j] * dm[j]))
        end
        rowT(k) = R[(k - 1) * Lay.neqn + Lay.it]
        for k in 1:st.nz
            @test isapprox(rowT(k), F[k + 1] - F[k]; rtol = 1e-10, atol = 1e-12 * maximum(abs, F))
        end
        @test F[6] != 0                                   # in-table conduction is active
    end

    @testset "E5 diagnostic" begin
        cfg, st = _edge_state(kin = :primordial_coupled)
        st.x_chem .= 0.0
        st.x_chem[I_HP, :] .= 0.5
        d = conduction_table_diagnostic(st, cfg)
        @test [e.zone for e in d] == collect(1:6)           # only the in-table zones, x_H+ = 0.5 < 0.99
        @test all(e -> e.ratio > 0 && isfinite(e.ratio), d)
        st.x_chem[I_HP, :] .= 1.0
        @test isempty(conduction_table_diagnostic(st, cfg))
        @test conduction_table_summary(st, cfg) == (0, 0.0)
        st.x_chem[I_HP, 3] = 0.2
        s = conduction_table_summary(st, cfg)
        @test s[1] == 1 && s[2] > 0
    end

    @testset "E6 nkcheck with zones on both sides of log rho = -6" begin
        cfg, st = _edge_state()
        bc = BoundarySpec(inner_kind = :wall, outer_kind = :wall)
        old = build_old_stage(st, cfg)
        st.rho .*= 1.02; st.T .*= 0.99
        r = nkcheck_av_sets(st, cfg, bc, 1e2, 0.5)
        @info "E6 nkcheck: max_rel_err=$(r.chk.max_rel_err) plateau_ok=$(r.chk.plateau_ok) worst_nonu=$(r.worst_nonu) uA=$(maximum(r.eA, init = 0.0)) (n=$(length(r.setA))) uB=$(maximum(r.eB, init = 0.0)) (n=$(length(r.setB)))"
        @test r.chk.ad_repeat_err == 0.0
        @test r.worst_nonu < 1e-6
        @test !isempty(r.setA)
        @test all(e < 1e-6 for e in r.eA)
        @test all(e < 1e-6 for e in r.eB)
    end
end
