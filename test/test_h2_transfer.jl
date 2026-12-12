module H2TransferChecks
using Test, ForwardDiff, Titan
using Titan.Constants, Titan.MultigroupRad, Titan.H2Levels, Titan.H2Lines

@testset "Constant-source transport from vacuum to diffusion" begin
    segment = H2Lines._segment
    @test segment(7.0, 1.0, 0.0, 2.0, 0.0, 3.0) == (7.0,7.0,0.0)
    for τ in (1e-22, 1e-16, 1e-8, prevfloat(1/64), 1/64, 0.5, 1.0, 40.0, 1e18)
        # BigFloat resolves the cancellation in the analytic mean. At the
        # series boundary subtraction costs up to 7 bits in Float64.
        t = BigFloat(τ)
        q = -expm1(-t)
        mean = Float64(1 - q/t)
        out,avg,diag = segment(0.0, τ, 0.25, 1.0, 0.75, 1.0)
        @test out ≈ Float64(q) rtol=4eps()
        @test avg ≈ mean rtol=128eps()
        @test diag ≈ 0.25mean rtol=128eps()
        _,transmitted,_ = segment(1.0, τ, 1.0, 0.0, 0.0, 0.0)
        @test transmitted ≈ Float64(q/t) rtol=4eps()
    end
end

@testset "H2Levels & H2Lines Tangent-Ray ALI with Continuum" begin
    m = DEFAULT_H2_MODEL
    @test maximum(lv.v for lv in m.levels) == 4
    @test count(lv -> lv.v >= 3, m.levels) > 20
    @test isempty(m.transitions)  # ExoMol RACPPK table not bundled (docs/MISSING_PHYSICS.md)

    # Calling h2_populations! without external tables throws an explicit error
    ws0 = H2Workspace(m)
    @test_throws ErrorException h2_populations!(zeros(length(m.levels)), ws0,
                                                2000.0, 1e4, 1e2, 1e3, 0.0, 0.0)

    # Build a small 4-level (para J=0,2; ortho J=1,3) tabulated model to verify GTH + ALI machinery
    sub_levs = [m.levels[m.idx_of[1, J + 1]] for J in 0:3]
    sub_levs = [H2Level(i, lv.v, lv.J, lv.E_cm, lv.E_erg, lv.g, lv.ortho)
                for (i, lv) in enumerate(sub_levs)]
    function _mk_tr(u, l, Aul)
        ΔE = sub_levs[u].E_erg - sub_levs[l].E_erg
        ν  = ΔE / H_PLANCK
        Bul = Aul * C_LIGHT^2 / (2.0 * H_PLANCK * ν^3)
        Blu = Bul * (sub_levs[u].g / sub_levs[l].g)
        return H2Transition(u, l, Aul, ν, ΔE, Bul, Blu)
    end
    # S(0): J=2->0 (para) and S(1): J=3->1 (ortho), Wolniewicz+98 A-values
    trs = [_mk_tr(3, 1, 2.94e-11), _mk_tr(4, 2, 4.76e-10)]
    idx_of = zeros(Int, 1, 4)
    for i in 1:4; idx_of[1, i] = i; end
    m_sub = H2Model(sub_levs, trs, idx_of, [2, 4], [1, 3])
    C_sub = zeros(Float64, 4, 4)
    C_sub[3, 1] = 1e-6; C_sub[4, 2] = 1e-6
    C_sub[2, 1] = 1e-8; C_sub[4, 3] = 1e-8

    ws = H2Workspace(m_sub)
    p1 = zeros(4)
    r1 = h2_populations!(p1, ws, 1200.0, 1e6, 1e5, 1e5, 0.0, 0.0; model = m_sub, C_deexc = C_sub)
    @test isapprox(sum(p1), 1.0; atol = 1e-13)
    @test all(p1 .>= 0.0)
    @test r1.Λ_rad > 0.0
    @test abs(r1.Λ_rad - r1.Λ_coll) / max(abs(r1.Λ_rad), 1e-30) < 1e-10

    # Exact LTE zero at J = B_ν(T)
    T_lte = 2000.0
    Btr = [(2.0 * H_PLANCK * tr.ν^3 / C_LIGHT^2) / expm1(min(H_PLANCK * tr.ν / (K_BOLTZ * T_lte), 700.0))
           for tr in m_sub.transitions]
    rlte = h2_populations!(p1, ws, T_lte, 1e6, 1e5, 1e5, 0.0, 1e2;
                           model = m_sub, C_deexc = C_sub, Jbar = Btr)
    @test abs(rlte.Λ_rad) < 1e-12 * max(1.0, abs(r1.Λ_rad))

    # Analytic GA08/HM79 cooling vanishes identically in LTE and is smooth across 6000 K
    b6 = zeros(6)
    planck_group_fracs!(b6, 2000.0, 6, collect(DEFAULT_MG6_EDGES_EV))
    @test abs(h2_cooling_analytic(2000.0, 1e6, 1e5, 1e5, 1.0, 1.0, A_RAD * 2000.0^4 * b6[1], b6[1])) < 1e-25
    @test h2_cooling_analytic(2000.0, 1e6, 1e5, 1e5, 1.0, 1.0, 0.0, b6[1]) > 0.0
    @test isfinite(ForwardDiff.derivative(t -> h2_cooling_analytic(t, 1e6, 1e5, 1e5, 1.0, 1.0, 0.0, b6[1]), 7500.0))

    # H2Lines 1D spherical tangent-ray ALI including continuum opacity chi_c
    nz = 6
    r  = collect(range(0.0, 1.0e15; length = nz + 1))
    T_vec  = fill(1200.0, nz)
    nH_v   = fill(1e6, nz)
    nH2_v  = fill(1e5, nz)
    nHe_v  = fill(1e5, nz)
    nHp_v  = fill(1e1, nz)
    ne_v   = fill(1e1, nz)
    chic_thin  = fill(1e-22, nz)
    chic_thick = fill(1e-12, nz) # τ_c ~ 1e3 >> 1
    Cz = [C_sub for _ in 1:nz]

    # (a) Isothermal LTE: T_cmb = T => Λ_net == 0 identically!
    ali = H2ALIWorkspace(nz, m_sub)
    stats = solve_h2_ali!(ali, r, T_vec, nH_v, nH2_v, nHe_v, nHp_v, ne_v, chic_thin;
                  T_cmb = 1200.0, model = m_sub, C_deexc_zones = Cz, max_iter = 10, tol = 1e-8)
    @test stats.converged
    # Compare the residual with spontaneous emission in the same gas. An
    # absolute cgs threshold could be larger than the signal itself.
    @test maximum(abs, ali.Λ_net) < 1e-10 * nH2_v[1] * r1.Λ_rad
    @test_throws DimensionMismatch solve_h2_ali!(ali, r[2:end], T_vec, nH_v, nH2_v, nHe_v, nHp_v, ne_v, chic_thin;
                                                model=m_sub, C_deexc_zones=Cz)
    @test_throws DimensionMismatch solve_h2_ali!(ali, r, T_vec, nH_v, nH2_v, nHe_v, nHp_v, ne_v, chic_thin;
                                                model=m_sub, C_deexc_zones=Cz[1:end-1])

    # (b) Optically thin escape (T_cmb = 54.5 K): Λ_net > 0 and Λ_net == Λ_coll!
    ali2 = H2ALIWorkspace(nz, m_sub)
    solve_h2_ali!(ali2, r, T_vec, nH_v, nH2_v, nHe_v, nHp_v, ne_v, chic_thin;
                  T_cmb = 54.5, model = m_sub, C_deexc_zones = Cz, max_iter = 15, tol = 1e-6)
    @test all(ali2.Λ_net .> 0.0)
    @test maximum(abs.(ali2.Λ_net .- ali2.Λ_coll) ./ max.(abs.(ali2.Λ_net), 1e-30)) < 1e-3

    # (c) Optically thick continuum chi_c suppresses net cooling toward LTE!
    ali3 = H2ALIWorkspace(nz, m_sub)
    solve_h2_ali!(ali3, r, T_vec, nH_v, nH2_v, nHe_v, nHp_v, ne_v, chic_thick;
                  T_cmb = 54.5, model = m_sub, C_deexc_zones = Cz, max_iter = 15, tol = 1e-6)
    @test ali3.Λ_net[1] < 0.05 * ali2.Λ_net[1]
end

end
