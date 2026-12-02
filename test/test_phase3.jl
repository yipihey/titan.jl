using Test
using LinearAlgebra
using ForwardDiff
using Titan
using Titan.Constants
using Titan.Config
using Titan.State
using Titan.IO
using Titan.FreeEnergyEOS
using Titan.MultigroupRad
using Titan.AtomicData
using Titan.LyaPressure
using Titan.ModelAtom
using Titan.H2Levels
using Titan.H2Lines
using Titan.PrimordialNet
using Titan.MultigroupOpacity
using Titan.Residuals
using Titan.EnergyLedger
using Titan.NewtonKrylov
using Titan.Trbdf2

@testset "Phase 3: Primordial Non-LTE Kinetics, 6-Group Opacities & RHD Benchmarks" begin

    # ==========================================================================
    # 1. AtomicData & LyaPressure unit verification
    # ==========================================================================
    @testset "AtomicData & LyaPressure" begin
        # John (1988) H⁻ bound-free: peak ~ 4.4e-17 cm² near 0.85 μm, zero beyond 1.6419 μm
        ν_peak = C_LIGHT / (0.85e-4)
        σ_peak = sigma_hm_bf(ν_peak)
        @test 3.8e-17 < σ_peak < 4.8e-17
        @test sigma_hm_bf(C_LIGHT / 1.7e-4) == 0.0
        @test k_hm_ff(C_LIGHT / 1.0e-4, 3000.0) > 0.0
        # AD-safe k_hm_ff, gaunt_ff, cia_coeffs
        @test isfinite(ForwardDiff.derivative(T -> k_hm_ff(C_LIGHT / 1.0e-4, T), 3000.0))
        @test isfinite(ForwardDiff.derivative(T -> gaunt_ff(1, T, 1e15), 1e4))
        @test isfinite(ForwardDiff.derivative(T -> cia_coeffs(C_LIGHT * 4200.0, T)[1], 2000.0))

        # Stobbe/Seaton H I, Verner He I, He II photoionization thresholds
        ν_H  = (13.65 * EV_ERG) / H_PLANCK
        ν_He1 = (24.7 * EV_ERG) / H_PLANCK
        ν_He2 = (54.6 * EV_ERG) / H_PLANCK
        @test 5.5e-18 < sigma_hyd_bf(1, 1, ν_H) < 7.0e-18
        @test sigma_hyd_bf(1, 1, 0.9 * ν_H) == 0.0
        @test 6.5e-18 < sigma_he1_bf(ν_He1) < 8.5e-18
        @test 1.3e-18 < sigma_hyd_bf(2, 1, ν_He2) < 1.8e-18

        # Audited Kokubo (2024) H(1s) Rayleigh + Raman & Pachucki (2000) He I Rayleigh
        sr_lo, sram_lo = kokubo_h_scatter(0.2)
        sr_expect = SIGMA_T * (81.0 / 64.0) * 0.2^4
        @test 0.9 < sr_lo / sr_expect < 1.2
        @test sram_lo == 0.0
        sr_lw, sram_lw = kokubo_h_scatter(0.86)
        @test sr_lw > 0.0 && sram_lw > 0.0
        @test sigma_ray_He(C_LIGHT / 2000e-8) > 0.0
        @test sigma_ray_H2(C_LIGHT / 2000e-8) > 0.0

        # CIA omitted until external HITRAN tables are bundled (see docs/MISSING_PHYSICS.md)
        k22, k2he, k2h = cia_coeffs(C_LIGHT * 4300.0, 2000.0)
        @test k22 == 0.0 && k2he == 0.0 && k2h == 0.0
        @test h2_lw_shield(0.0, 1000.0) == 1.0
        @test 0.0 < h2_lw_shield(1e22, 1000.0) < 1e-3
        @test IMPACT_CAL == 0.2

        # LyaPressure derived atomic line parameters & Voigt single-flight escape probability (Irons 1979)
        σ0_1e4, av_1e4 = lya_sigma0_av(1e4)
        @test isapprox(σ0_1e4, 5.898e-14; rtol = 5e-3)
        @test av_1e4 > 1e-4 && av_1e4 < 1e-3
        @test isapprox(lya_escape_prob(0.0, 1e4), 1.0; atol = 1e-12)
        # Small-τ0 Parseval limit: β_V(τ0, a) = 1 - τ0 * H(√2 a, 0) / (2√2) + O(τ0²)
        @test isapprox(lya_escape_prob(1e-6, 1e4), 1.0 - 1e-6 * voigt_H(sqrt(2.0) * av_1e4, 0.0) / (2.0 * sqrt(2.0)); atol = 1e-10)
        # Lorentz-wing asymptote at a_v τ0 >> 1: β_V -> (2 / π^(1/4)) √(a_v / τ0)
        @test isapprox(lya_escape_prob(1e9, 1e4), (2.0 / π^0.25) * sqrt(av_1e4 / 1e9); rtol = 1e-3)
        @test isfinite(ForwardDiff.derivative(t -> lya_escape_prob(t, 1e4), 10.0))
    end

    # ==========================================================================
    # 2. ModelAtom: Unified CRAtom Exact LTE Detailed Balance & Zero-Group Cooling
    # ==========================================================================
    @testset "ModelAtom Unified CRAtom LTE Detailed Balance & ng == 0 Cooling" begin
        edges6 = collect(DEFAULT_MG6_EDGES_EV)
        cr_H, cr_He1, cr_He2 = get_cr_atoms(6, edges6)
        for (T, ρ) in ((1.2e4, 1e-10), (2.5e4, 1e-8), (6.0e4, 1e-6))
            eq = equilibrate(ρ, T; X = 0.75, Y = 0.25, Z = 0.0)
            b6 = zeros(6)
            planck_group_fracs!(b6, T, 6, edges6)
            E_eq = A_RAD * T^4 .* b6
            nc = eq.ne + eq.nH + eq.nH2 + eq.nHe + eq.nHep
            par = DEFAULT_HSPAR
            α3_H = par.α_ub_H^3; α3_He = par.α_ub_He^3
            eqk = equilibrium_constants(T, eq.nH2, eq.nH, eq.nHp, eq.nHe, eq.nHep, eq.nHepp, eq.ne; par)
            _, dμ_H, dμ_Hp, dμ_He, dμ_Hep, dμ_Hepp, dμ_e = eqk.dμ
            dlnZ_H   = lnZ_atom(HI_DATA,   T, nc, α3_H)  - eqk.lnZH_id
            dlnZ_He  = lnZ_atom(HEI_DATA,  T, nc, α3_He) - eqk.lnZHe_id
            dlnZ_Hep = lnZ_atom(HEII_DATA, T, nc, α3_He) - eqk.lnZHep_id
            dmu_H   = (dμ_H   + dlnZ_H)   - dμ_Hp   - dμ_e
            dmu_He2 = (dμ_Hep + dlnZ_Hep) - dμ_Hepp - dμ_e
            dmu_He1 = (dμ_He  + dlnZ_He)  - (dμ_Hep + dlnZ_Hep) - dμ_e - nc * α3_He * HEII_DATA[1][3]
            cr_t = solve_cr_triplet(T, eq.ne, eq.nH, eq.nHp, eq.nHe, eq.nHep, eq.nHepp,
                                    E_eq, 6, edges6; dr = 1e14, nc, α3_H, α3_He,
                                    dmu_H, dmu_He1, dmu_He2)
            # Exact LTE zero: net bound-bound cooling vanishes to machine precision!
            for (cm, res) in ((cr_H, cr_t.H), (cr_He1, cr_t.He1), (cr_He2, cr_t.He2))
                gross = max(1.0, sum(res.n_lev[ln.u] * ln.Aul * ln.ΔE for ln in cm.lines))
                @test abs(res.Λ_bb_tot) < 1e-10 * gross
                res.n_lev[1] > 1e-100 || continue
                rat_num = res.n_lev[2] / res.n_lev[1]
                rat_eq  = (cm.g[2] / cm.g[1]) * exp(-(cm.E[2] - cm.E[1]) / (K_BOLTZ * T) - nc * (cm.v_ub[2] - cm.v_ub[1]))
                @test isapprox(rat_num, rat_eq; rtol = 1e-10)
            end
        end

        # Zero-group (ng == 0) unified CR cooling: positive when thin & smooth ForwardDiff derivative!
        T = 1.5e4
        cr0 = solve_cr_triplet(T, 1e3, 1e4, 1e3, 1e3, 1e2, 10.0, Float64[], 0, Float64[]; dr = 1e12)
        @test cr0.H.Λ_bb_tot + cr0.He1.Λ_bb_tot + cr0.He2.Λ_bb_tot > 0.0
        @test cr0.H.Λ_rec + cr0.He1.Λ_rec + cr0.He2.Λ_rec > 0.0
        dΛ_dT = ForwardDiff.derivative(t -> begin
            r = solve_cr_triplet(t, 1e3, 1e4, 1e3, 1e3, 1e2, 10.0, Float64[], 0, Float64[]; dr = 1e12)
            r.H.Λ_bb_tot + r.He1.Λ_bb_tot + r.He2.Λ_bb_tot + r.H.Λ_rec
        end, T)
        @test isfinite(dΛ_dT)
    end

    # ==========================================================================
    # 3. Table-Driven H2Levels (GTH) & H2Lines ALI + Published GA08/HM79 Cooling
    # ==========================================================================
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
        solve_h2_ali!(ali, r, T_vec, nH_v, nH2_v, nHe_v, nHp_v, ne_v, chic_thin;
                      T_cmb = 1200.0, model = m_sub, C_deexc_zones = Cz, max_iter = 10, tol = 1e-8)
        @test maximum(abs, ali.Λ_net) < 1e-10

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

    # ==========================================================================
    # 4. FreeEnergyEOS.delta_mu_ex_7 (SDual{7}) Exactness & Zero Nesting
    # ==========================================================================
    @testset "SDual7 delta_mu_ex_7 Exactness vs ForwardDiff.gradient" begin
        for (T, nH2, nH, nHp, nHe, nHep, nHepp) in (
            (3000.0, 1e14, 1e15, 1e11, 1e14, 1e8, 1e5),
            (2.0e4,  1e10, 1e16, 1e18, 1e15, 1e17, 1e14),
            (1.0e5,  1e6,  1e12, 1e20, 1e10, 1e18, 1e19),
            (5000.0, 1e21, 1e20, 1e16, 1e20, 1e12, 1e8), # dense BMCSL + Coulomb!
        )
            ne = nHp + nHep + 2.0 * nHepp
            g_sd = delta_mu_ex_7(T, nH2, nH, nHp, nHe, nHep, nHepp, ne)
            v0   = [nH2, nH, nHp, nHe, nHep, nHepp, ne]
            g_fd = ForwardDiff.gradient(v -> f_excess_7(T, v[1], v[2], v[3], v[4], v[5], v[6], v[7]), v0) ./ (K_BOLTZ * T)
            for i in 1:7
                @test isapprox(g_sd[i], g_fd[i]; rtol = 1e-11, atol = 1e-12)
            end
        end
        # Works inside outer ForwardDiff.Dual with ZERO tag conflict!
        dT = ForwardDiff.derivative(t -> delta_mu_ex_7(t, 1e18, 1e19, 1e17, 1e18, 1e16, 1e15, 1e17 + 1e16 + 2e15)[2], 1.5e4)
        @test isfinite(dT)
    end

    # ==========================================================================
    # 5. HARD CI GATE 4: Continuous Non-LTE -> LTE Limit (Zero Jump!)
    # ==========================================================================
    @testset "HARD CI GATE 4: Continuous Non-LTE -> LTE Limit" begin
        pt = DEFAULT_PHOTO_MG6
        ot = default_opac_mg6()
        edges = collect(DEFAULT_MG6_EDGES_EV)
        X, Y = 0.75, 0.25

        # (a) Exact detailed balance: primordial_rhs === 0 at FreeEnergyEOS.equilibrate & E_g = a T⁴ b_g(T)!
        for (ρ, T) in (
            (1e-16, 1200.0),
            (1e-12, 3500.0),
            (1e-10, 1.2e4),
            (1e-8,  3.5e4),
            (1e-5,  8.0e4),
            (1e-3,  1.5e4),
        )
            eq = equilibrate(ρ, T; X, Y, Z = 0.0)
            nH_tot  = ρ * X / M_H
            nHe_tot = ρ * Y / M_HE
            xHp   = eq.nHp / nH_tot
            xH2   = 2.0 * eq.nH2 / nH_tot
            xHep  = eq.nHep / nHe_tot
            xHepp = eq.nHepp / nHe_tot
            b_g = zeros(6)
            planck_group_fracs!(b_g, T, 6, edges)
            E_eq = A_RAD * T^4 .* b_g

            rhs = primordial_rhs(ρ, T, xHp, xH2, xHep, xHepp, E_eq, b_g, pt; X, Y)
            rate_scale = max(1.0, nH_tot * 1e-10, abs(rhs.Γ_h1), abs(rhs.Γ_he1), abs(rhs.Γ_he2),
                             eq.ne * max(k_coll_ion_H(T), k_coll_ion_He1(T), k_coll_ion_He2(T)))
            @test abs(rhs.dx_Hp)   < 1e-10 * rate_scale
            @test abs(rhs.dx_H2)   < 1e-10 * rate_scale
            @test abs(rhs.dx_Hep)  < 1e-10 * rate_scale
            @test abs(rhs.dx_Hepp) < 1e-10 * rate_scale

            # Exact EOS identity: eos_nonlte_dens(x_eq) == eos_lte(ρ, T) to < 1e-11!
            u_nl, p_nl = eos_nonlte_dens(ρ, T, eq.nH2, eq.nH, eq.nHp, eq.nHe, eq.nHep, eq.nHepp)
            lte = eos_lte(ρ, T; X, Y, Z = 0.0)
            @test isapprox(u_nl, lte.e; rtol = 1e-11)
            @test isapprox(p_nl, lte.P; rtol = 1e-11)

            # Exact MultigroupOpacity LTE identity: κ_E == κ_P and c κ_E E_eq == emiss!
            χR = zeros(6); κP = zeros(6); κE = zeros(6); em = zeros(6)
            eval_multigroup_opacity!(χR, κP, κE, em, ρ, T, E_eq, b_g,
                                     eq.nH, eq.nHp, eq.nH2, eq.nHe, eq.nHep, eq.nHepp,
                                     eq.ne, rhs.nHm, rhs.K_H, rhs.K_He1, rhs.K_He2, ot;
                                     X, Y, K_Hm1_noexp = rhs.K_Hm1_noexp, cr_trip = rhs.cr_trip)
            for g in 1:6
                @test isapprox(κE[g], κP[g]; rtol = 1e-12)
                if E_eq[g] > 1e-150
                    @test isapprox(C_LIGHT * κE[g] * E_eq[g], em[g]; rtol = 1e-9)
                end
            end
        end

        # (b) Dynamic relaxation of coupled 6-group RHD box from far-from-equilibrium IC to exact FreeEnergyEOS LTE!
        cfg_lte = TitanConfig(
            mesh = MeshConfig(geometry = :planar, mode = :eulerian, regular_centre = false),
            hydro = HydroConfig(gravity = :none),
            radiation = RadiationConfig(enabled = true, ngroups = 6, edges_ev = copy(edges), t_cmb = 1.0e4),
            microphysics = MicrophysicsConfig(eos = :free_energy, opacity = :multigroup_primordial,
                                              kinetics = :primordial_coupled,
                                              include_deuterium = false, include_h2_ali = false,
                                              include_nucnet = false, include_neutrinos = false),
            convection = ConvectionConfig(enabled = false),
            solver = SolverConfig(integrator = :be, dt_init = 1e-2, dt_max = 1e8, dt_min = 1e-10,
                                  max_steps = 50, newton_tol = 1e-7, use_krylov = true),
        )
        nz_b = 4
        st = SimState(nz_b, cfg_lte)
        st.r .= collect(range(0.0, 1.0e12; length = nz_b + 1))
        st.rho .= 1.0e-8
        st.T   .= 1.2e4
        st.m   .= [0.0; cumsum(st.rho .* diff(st.r))]
        b_eq = zeros(6)
        planck_group_fracs!(b_eq, 1.2e4, 6, edges)
        for k in 1:nz_b, g in 1:6
            st.E[g, k] = A_RAD * (1.2e4)^4 * b_eq[g]
        end
        # Start FAR from equilibrium (nearly neutral instead of mostly ionized!)
        st.x_chem[I_HP, :]   .= 0.05
        st.x_chem[I_H2, :]   .= 1e-3
        st.x_chem[I_HEP, :]  .= 1e-4
        st.x_chem[I_HEPP, :] .= 1e-8
        bc_box = BoundarySpec(inner_kind = :wall, outer_kind = :wall,
                              rad_inner = :reflect, rad_outer = :reflect)
        L_b = EqLayout(cfg_lte)
        nk_b = NKWorkspace(L_b.neqn, nz_b + 1; max_gmres = 30)
        for _ in 1:25
            res = advance_step!(st, nk_b, cfg_lte, bc_box, L_b)
            @test res.ok
            st.time > 1e6 && break
        end
        # At final settled (ρ, T), verify coupled non-LTE species & EOS match FreeEnergyEOS.eos_lte to < 1e-5!
        T_fin = st.T[2]
        ρ_fin = st.rho[2]
        lte_fin = eos_lte(ρ_fin, T_fin; X, Y, Z = 0.0)
        @test isapprox(st.x_chem[I_HP, 2],  lte_fin.xHp;  atol = 1e-5, rtol = 1e-4)
        @test isapprox(st.x_chem[I_H2, 2],  lte_fin.fH2;  atol = 1e-5, rtol = 1e-4)
        @test isapprox(st.x_chem[I_HEP, 2], lte_fin.xHep; atol = 1e-5, rtol = 1e-4)
        p_fin, u_fin, _ = eval_eos(ρ_fin, T_fin, cfg_lte; x_chem = view(st.x_chem, :, 2))
        @test isapprox(p_fin, lte_fin.P; rtol = 1e-5)
        @test isapprox(u_fin, lte_fin.e; rtol = 1e-5)
    end

    # ==========================================================================
    # 6. HARD CI GATES 1-3 on Full 24-Unknown/Zone System
    #    (5 hydro + 12 MG6 + 6 primordial species incl. D/HD + 1 TDC w + Lyα!)
    # ==========================================================================
    @testset "HARD CI GATES 1-3: Full 24-Unknown/Zone Coupled System" begin
        edges = collect(DEFAULT_MG6_EDGES_EV)
        cfg_full = TitanConfig(
            mesh = MeshConfig(geometry = :spherical, mode = :eulerian, regular_centre = true),
            hydro = HydroConfig(gravity = :newtonian),
            radiation = RadiationConfig(enabled = true, ngroups = 6, edges_ev = copy(edges),
                                        t_cmb = 54.5, lya_pressure = false),
            microphysics = MicrophysicsConfig(eos = :free_energy, opacity = :multigroup_primordial,
                                              kinetics = :primordial_coupled,
                                              include_deuterium = true, include_h2_ali = false,
                                              include_nucnet = false, include_neutrinos = false),
            convection = ConvectionConfig(enabled = true, alpha_mlt = 1.5),
            solver = SolverConfig(integrator = :be, dt_init = 1e3, dt_min = 1e-8,
                                  newton_tol = 1e-6, use_krylov = true),
        )
        L_full = EqLayout(cfg_full)
        @test L_full.neqn == 24 # 5 + 12 + 6 + 1!
        nz = 8
        st = SimState(nz, cfg_full)
        st.r .= collect(range(0.0, 4.0e14; length = nz + 1))
        for k in 1:nz
            frac = (k - 0.5) / nz
            st.rho[k] = 1e-10 * exp(-1.5 * frac)
            st.T[k]   = 8000.0 * exp(-0.8 * frac)
            b_k = zeros(6)
            planck_group_fracs!(b_k, st.T[k], 6, edges)
            for g in 1:6
                st.E[g, k] = max(0.8 * A_RAD * st.T[k]^4 * b_k[g], 1e-30)
            end
        end
        st.m[1] = 0.0
        for k in 1:nz
            dV = (4.0 * π / 3.0) * (st.r[k + 1]^3 - st.r[k]^3)
            st.m[k + 1] = st.m[k] + st.rho[k] * dV
        end
        for j in 2:nz
            st.u[j] = -1e6 * (j / nz)
            st.w[j] = 5e3
        end
        # Non-equilibrium coupled primordial abundances (including D+, HD!)
        st.x_chem[I_HP, :]   .= 0.15
        st.x_chem[I_H2, :]   .= 0.08
        st.x_chem[I_HEP, :]  .= 0.02
        st.x_chem[I_HEPP, :] .= 1e-5
        st.x_chem[I_DP, :]   .= 0.12
        st.x_chem[I_HD, :]   .= 0.10

        bc_full = BoundarySpec(inner_kind = :wall, outer_kind = :wall,
                               rad_inner = :reflect, rad_outer = :cmb, T_rad_outer = 54.5)
        old_full = build_old_stage(st, cfg_full)

        # HARD CI GATE 1: nkcheck < 1e-6 on ALL 24 equations (ZERO exemptions!)
        chk = nkcheck(st, old_full, cfg_full, bc_full, 1e6, 1.0)
        @test chk.max_rel_err < 1e-6

        # HARD CI GATE 2: Closed ETOTMON on closed spherical 6-group non-LTE coupled step (convection off for exact step ledger)
        cfg_cons = TitanConfig(
            mesh = MeshConfig(geometry = :spherical, mode = :lagrangian, regular_centre = true),
            hydro = HydroConfig(gravity = :newtonian),
            radiation = RadiationConfig(enabled = true, ngroups = 6, edges_ev = copy(edges),
                                        t_cmb = 54.5, lya_pressure = false),
            microphysics = MicrophysicsConfig(eos = :free_energy, opacity = :multigroup_primordial,
                                              kinetics = :primordial_coupled,
                                              include_deuterium = true, include_h2_ali = false,
                                              include_nucnet = false, include_neutrinos = false),
            convection = ConvectionConfig(enabled = false),
            solver = SolverConfig(integrator = :be, theta_be = 0.5, dt_init = 1e2,
                                  newton_tol = 1e-8, use_krylov = true),
        )
        L_c = EqLayout(cfg_cons)
        st_c = SimState(nz, cfg_cons)
        st_c.r .= st.r; st_c.m .= st.m; st_c.rho .= st.rho; st_c.T .= st.T
        st_c.E .= st.E; st_c.x_chem .= st.x_chem
        bc_c = BoundarySpec(inner_kind = :wall, outer_kind = :wall,
                            rad_inner = :reflect, rad_outer = :cmb, T_rad_outer = 54.5)
        nk_c = NKWorkspace(L_c.neqn, nz + 1; max_gmres = 40)
        st_before = copy(st_c)
        r_step = advance_step!(st_c, nk_c, cfg_cons, bc_c, L_c)
        @test r_step.ok
        rep = check_step_energy(st_before, st_c, cfg_cons, bc_c, r_step.dt_used, 0.5)
        @test rep.rel_imbalance < 1e-9

        # HARD CI GATE 3: Exact HDF5 Restart Bit-Identity (with x_chem + h2_pops!)
        st_r = SimState(nz, cfg_cons; nh2lev = length(DEFAULT_H2_MODEL.levels))
        st_r.r .= st.r; st_r.m .= st.m; st_r.rho .= st.rho; st_r.T .= st.T
        st_r.E .= st.E; st_r.x_chem .= st.x_chem
        st_r.h2_pops[1, :] .= 1.0
        advance_step!(st_r, nk_c, cfg_cons, bc_c, L_c)
        tmp = tempname() * ".h5"
        save_checkpoint(tmp, st_r, cfg_cons)
        st_r2, cfg_r2 = load_checkpoint(tmp)
        rm(tmp; force = true)
        @test isequal(st_r, st_r2)
        @test cfg_r2 == cfg_cons
        for _ in 1:3
            advance_step!(st_r,  nk_c, cfg_cons, bc_c, L_c)
            advance_step!(st_r2, nk_c, cfg_r2,   bc_c, L_c)
        end
        @test isequal(st_r, st_r2)
    end

    # ==========================================================================
    # 7. Benchmark 1: Omukai (1998/2001) Spherical Primordial Collapse
    #    (Actual v2 1D Implicit RHD + N=6 from IC + Coupled Primordial Kinetics)
    # ==========================================================================
    @testset "RHD Benchmark: Omukai98/01 6-Group Primordial Collapse" begin
        edges = collect(DEFAULT_MG6_EDGES_EV)
        cfg_om = TitanConfig(
            mesh = MeshConfig(geometry = :spherical, mode = :lagrangian, regular_centre = true),
            hydro = HydroConfig(gravity = :newtonian, av_coeff = 2.0),
            radiation = RadiationConfig(enabled = true, ngroups = 6, edges_ev = copy(edges), t_cmb = 54.5),
            microphysics = MicrophysicsConfig(eos = :free_energy, opacity = :multigroup_primordial,
                                              kinetics = :primordial_coupled,
                                              include_deuterium = true, include_h2_ali = false,
                                              include_nucnet = false, include_neutrinos = false),
            convection = ConvectionConfig(enabled = false),
            solver = SolverConfig(integrator = :trbdf2, dt_init = 1e4, dt_min = 1e-4, dt_max = 1e12,
                                  newton_tol = 1e-6, dterr_rtol = 0.05, use_krylov = true),
        )
        nz = 16
        st = SimState(nz, cfg_om)
        # Classic Omukai (1998) Jeans-unstable uniform primordial cloud: M ~ 18 M☉ >> M_J, n_H ~ 1e9 cm⁻³, T = 300 K
        ρ_0   = 2.5e-15
        R_out = 1.5e16
        st.r .= [R_out * ((j - 1) / nz)^1.25 for j in 1:(nz + 1)]
        st.m[1] = 0.0
        b_cmb = zeros(6)
        planck_group_fracs!(b_cmb, 54.5, 6, edges)
        for k in 1:nz
            st.rho[k] = ρ_0
            st.T[k]   = 300.0
            dV = (4.0 * π / 3.0) * (st.r[k + 1]^3 - st.r[k]^3)
            st.m[k + 1] = st.m[k] + st.rho[k] * dV
            for g in 1:6
                st.E[g, k] = max(A_RAD * 54.5^4 * b_cmb[g], 1e-12)
            end
        end
        # Primordial pre-collapse non-LTE abundances: low H₂ (1e-3), residual free electrons (1e-5)
        st.x_chem[I_HP, :]   .= 1e-5
        st.x_chem[I_H2, :]   .= 1e-3
        st.x_chem[I_HEP, :]  .= 1e-10
        st.x_chem[I_HEPP, :] .= 1e-14
        st.x_chem[I_DP, :]   .= 1e-5
        st.x_chem[I_HD, :]   .= 1e-5

        bc_om = BoundarySpec(inner_kind = :wall, outer_kind = :constant_p,
                             p_outer = eval_eos(st.rho[nz], st.T[nz], cfg_om; x_chem = view(st.x_chem, :, nz))[1],
                             rad_inner = :reflect, rad_outer = :cmb, T_rad_outer = 54.5)
        L_om  = EqLayout(cfg_om)
        nk_om = NKWorkspace(L_om.neqn, nz + 1; max_gmres = 40)

        ρ0_c = st.rho[1]
        xH2_0 = st.x_chem[I_H2, 1]
        n_ok = 0
        for _ in 1:65
            res = advance_step!(st, nk_om, cfg_om, bc_om, L_om)
            res.ok || break
            n_ok += 1
            st.rho[1] > 10.0 * ρ0_c && break
        end
        @test n_ok >= 15
        @test st.rho[1] > 2.0 * ρ0_c
        @test minimum(st.u) < -1e4
        @test st.x_chem[I_H2, 1] > 5.0 * xH2_0
        @test st.F[1, nz + 1] > 0.0
    end

    # ==========================================================================
    # 8. Benchmark 2: Whalen (2004) H II / He III Ionization-Front Breakout
    #    (Actual v2 1D Implicit RHD + N=6 from IC + Central 8×10⁴ K Pop III Source)
    # ==========================================================================
    @testset "RHD Benchmark: Whalen04 6-Group H II / He III I-Front Breakout" begin
        edges = collect(DEFAULT_MG6_EDGES_EV)
        cfg_wh = TitanConfig(
            mesh = MeshConfig(geometry = :spherical, mode = :lagrangian, regular_centre = false),
            hydro = HydroConfig(gravity = :none, av_coeff = 2.0),
            radiation = RadiationConfig(enabled = true, ngroups = 6, edges_ev = copy(edges),
                                        t_cmb = 54.5, lya_pressure = false),
            microphysics = MicrophysicsConfig(eos = :free_energy, opacity = :multigroup_primordial,
                                              kinetics = :primordial_coupled,
                                              include_deuterium = false, include_h2_ali = false,
                                              include_nucnet = false, include_neutrinos = false),
            convection = ConvectionConfig(enabled = false),
            solver = SolverConfig(integrator = :be, theta_be = 1.0, dt_init = 1e-1, dt_min = 1e-6, dt_max = 1e9,
                                  newton_tol = 1e-6, use_krylov = true),
        )
        nz = 16
        st = SimState(nz, cfg_wh)
        R_in  = 1.0e13
        R_out = 5.0e14
        st.r .= [R_in * (R_out / R_in)^((j - 1) / nz) for j in 1:(nz + 1)]
        st.rho .= 2.2e-20 # n_H ~ 1e4 cm⁻³
        st.T   .= 500.0
        st.m[1] = 0.0
        b_cmb = zeros(6)
        planck_group_fracs!(b_cmb, 54.5, 6, edges)
        for k in 1:nz
            dV = (4.0 * π / 3.0) * (st.r[k + 1]^3 - st.r[k]^3)
            st.m[k + 1] = st.m[k] + st.rho[k] * dV
            for g in 1:6
                st.E[g, k] = max(A_RAD * 54.5^4 * b_cmb[g], 1e-30)
            end
        end
        st.x_chem[I_HP, :]   .= 1e-6
        st.x_chem[I_H2, :]   .= 1e-5
        st.x_chem[I_HEP, :]  .= 1e-8
        st.x_chem[I_HEPP, :] .= 1e-10

        bc_wh = BoundarySpec(inner_kind = :wall, outer_kind = :wall,
                             rad_inner = :incident, T_rad_inner = 8.0e4,
                             rad_outer = :cmb, T_rad_outer = 54.5)
        L_wh  = EqLayout(cfg_wh)
        nk_wh = NKWorkspace(L_wh.neqn, nz + 1; max_gmres = 40)

        # Verify Gate 1 (nkcheck) on this ionizing-front configuration too!
        old_wh = build_old_stage(st, cfg_wh)
        chk_wh = nkcheck(st, old_wh, cfg_wh, bc_wh, 1e3, 1.0)
        @test chk_wh.max_rel_err < 1e-6

        n_ok = 0
        max_imb = 0.0
        for _ in 1:40
            st_prev = copy(st)
            res = advance_step!(st, nk_wh, cfg_wh, bc_wh, L_wh)
            res.ok || break
            n_ok += 1
            rep = check_step_energy(st_prev, st, cfg_wh, bc_wh, res.dt_used, 1.0)
            max_imb = max(max_imb, rep.rel_imbalance)
            (n_ok >= 3 && st.x_chem[I_HP, 1] > 0.9 && st.T[1] > 7.5e3 && maximum(st.u) > 5e4) && break
        end
        @test n_ok >= 3
        @test st.x_chem[I_HP, 1] > 0.9
        @test (st.x_chem[I_HEP, 1] + st.x_chem[I_HEPP, 1]) > 0.5
        @test st.T[1] > 7.5e3 # Photoionized primordial H II region with multilevel CR cooling
        @test st.x_chem[I_H2, 1] < 1e-6
        @test maximum(st.u) > 1e4
        @test max_imb < 1e-6
    end

end

@testset "nkcheck: :primordial_coupled ng=0 (off rate-fit switch temperatures)" begin
    # k_hm_hp_h2p (8000 K) and k_hm_attach (6000 K) are discontinuous piecewise fits
    # (docs/MISSING_PHYSICS.md); states must not sit exactly on those T. Zones 3,4 are placed off them.
    # Eulerian state: u = 0 exactly lies on the upwind/limiter/AV kinks of the advective flux
    # (MeshMotion.vanleer_face `value(v_adv) >= 0`), which gives a constant ~3e-5 energy-row AD/FD
    # mismatch that is a kink, not an AD defect; use a non-degenerate, expanding u profile.
    cfg = TitanConfig(mesh = MeshConfig(geometry = :planar, mode = :eulerian, regular_centre = false),
        hydro = HydroConfig(gravity = :none), radiation = RadiationConfig(enabled = false),
        microphysics = MicrophysicsConfig(eos = :free_energy, opacity = :multigroup_primordial,
            kinetics = :primordial_coupled, include_deuterium = false, include_h2_ali = false,
            include_nucnet = false, include_neutrinos = false),
        convection = ConvectionConfig(enabled = false))
    nz = 4
    st = SimState(nz, cfg)
    st.r .= collect(range(0.0, 1e12; length = nz + 1)); st.rho .= 1e-8
    st.T .= [1.2e4, 1.0e4, 8123.4, 6234.5]
    st.u .= 1e3 .* [1.0, 1.5, 2.2, 3.0, 4.0]
    st.m .= [0.0; cumsum(st.rho .* diff(st.r))]
    st.x_chem[I_HP, :] .= 0.05; st.x_chem[I_H2, :] .= 1e-3
    st.x_chem[I_HEP, :] .= 1e-4; st.x_chem[I_HEPP, :] .= 1e-8
    bc = BoundarySpec(inner_kind = :wall, outer_kind = :wall, rad_inner = :reflect, rad_outer = :reflect)
    old = build_old_stage(st, cfg)
    chk = nkcheck(st, old, cfg, bc, 1e2, 1.0)
    # measured: max 4.5e-7 (row 5 energy; FD noise), x_H2 row 7 5.6e-10, row 4 1.8e-7
    @test chk.ad_repeat_err == 0.0
    @test chk.max_rel_err < 1.5e-6
    @test chk.per_eq_max[7] < 1e-8
    @test all(chk.per_eq_max .< 1.5e-6)

    # TDC (lagrangian spherical, w > 0): measured max 8.9e-8
    cfgt = TitanConfig(mesh = MeshConfig(geometry = :spherical, mode = :lagrangian, regular_centre = true),
        hydro = HydroConfig(gravity = :newtonian), radiation = RadiationConfig(enabled = false),
        microphysics = MicrophysicsConfig(eos = :free_energy, opacity = :multigroup_primordial,
            kinetics = :primordial_coupled, include_deuterium = false, include_h2_ali = false,
            include_nucnet = false, include_neutrinos = false),
        convection = ConvectionConfig(enabled = true, alpha_mlt = 1.5))
    stt = SimState(nz, cfgt)
    stt.r .= collect(range(0.0, 1e12; length = nz + 1)); stt.rho .= [1e-8, 8e-9, 6e-9, 5e-9]
    stt.T .= [1.2e4, 1.0e4, 8123.4, 6234.5]
    stt.m[1] = 0.0
    for k in 1:nz
        stt.m[k + 1] = stt.m[k] + stt.rho[k] * (4π / 3) * (stt.r[k + 1]^3 - stt.r[k]^3)
    end
    stt.x_chem[I_HP, :] .= 0.05; stt.x_chem[I_H2, :] .= 1e-3
    stt.x_chem[I_HEP, :] .= 1e-4; stt.x_chem[I_HEPP, :] .= 1e-8
    stt.w[2:nz] .= 1e4
    bct = BoundarySpec(inner_kind = :wall, outer_kind = :constant_p, p_outer = 1e3,
                       rad_inner = :reflect, rad_outer = :reflect)
    chkt = nkcheck(stt, build_old_stage(stt, cfgt), cfgt, bct, 1e2, 1.0)
    @test chkt.ad_repeat_err == 0.0
    @test chkt.max_rel_err < 3e-7
end
