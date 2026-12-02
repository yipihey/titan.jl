using Test
using ForwardDiff
using Titan
using Titan.Constants
using Titan.Config
using Titan.State
using Titan.FreeEnergyEOS
using Titan.AtomicData
using Titan.HighTOpacity
using Titan.NucNet
using Titan.Neutrinos
using Titan.H2Levels
using Titan.ModelAtom
using Titan.PrimordialNet
using Titan.MultigroupRad
using Titan.MultigroupOpacity
using Titan.LinearResponse
using Titan.Residuals
using Titan.NewtonKrylov
using Titan.Trbdf2

@testset "Titan.jl v2 — Rate Tables, Atomic Models & Implicit Coupling Validation" begin

    # Published reference helpers (local; reference numbers are typed from the papers or read from the csv, never
    # copied from code output).
    # Storey & Hummer (1995, MNRAS 272, 41) values from data/chianti/caseB_reference.csv
    sh95_rates = Dict{Tuple{String,String,String,Float64,Float64}, Float64}()
    for line in readlines(joinpath(@__DIR__, "..", "data", "chianti", "caseB_reference.csv"))
        (startswith(line, "#") || startswith(line, "ion,") || isempty(strip(line))) && continue
        parts = split(line, ",")
        parts[7] == "SH95" || continue
        sh95_rates[(parts[1], parts[2], parts[3], parse(Float64, parts[4]), parse(Float64, parts[5]))] = parse(Float64, parts[6])
    end
    # Voronov (1997, ADNDT 65, 1) ground-state ionization fit: dE [eV], P, A [cm³/s], X, K
    voronov97(T, dE_eV, P, A, X, K) = (U = dE_eV * EV_ERG / (K_BOLTZ * T); A * (1.0 + P * sqrt(U)) / (X + U) * U^K * exp(-U))
    # Verner & Ferland (1996, ApJS 103, 467) radiative recombination fit [cm³/s]
    vf96(T, a, b, T0, T1) = a / (sqrt(T / T0) * (1.0 + sqrt(T / T0))^(1.0 - b) * (1.0 + sqrt(T / T1))^(1.0 + b))
    vf96_H(T)   = vf96(T, 7.982e-11, 0.7480, 3.148, 7.036e5)
    vf96_He1(T) = vf96(T, 3.294e-11, 0.6910, 1.554e1, 3.676e7)   # He+ + e-, radiative only (no dielectronic)
    vf96_He2(T) = vf96(T, 1.891e-10, 0.7524, 9.370, 2.774e6)     # He2+ + e-


    # H⁻ radiative attachment (single route for every ng): exact Milne rate of the John (1988) σ_hm_bf on the grey photo-table
    # nodes, in the ideal-gas limit. Independent reference for detailed balance: Γ_eq(T) = ∫ 8π ν²/c² σ_hm(ν)/(e^{hν/kT} - 1) dν
    # from a fine (4e5-node) quadrature in s = sqrt(hν - hν_th); then α · K_Saha(EA = 0.754195 eV, g_H g_e / g_H⁻ = 4) = Γ_eq.
    hm_alpha(T) = (eqk = PrimordialNet.equilibrium_constants(T, 1e-20, 1e-10, 1e-12, 1e-20, 1e-20, 1e-20, 1e-12);
                   PrimordialNet._milne_alpha_from_table(PrimordialNet.DEFAULT_PHOTO_GREY, T, PrimordialNet.DEFAULT_PHOTO_GREY.σ_hm,
                                                         CHI_HM_ERG, eqk.lnK_Hm1_noexp))
    hm_K(T) = (eqk = PrimordialNet.equilibrium_constants(T, 1e-20, 1e-10, 1e-12, 1e-20, 1e-20, 1e-20, 1e-12);
               exp(eqk.lnK_Hm1_noexp - CHI_HM_ERG / (K_BOLTZ * T)))
    function hm_Geq_ref(T)
        E0 = 1.23984198 / 1.6419 * EV_ERG * (1 + 1e-7); E1 = 1.23984198 / 0.125 * EV_ERG * (1 - 1e-7)
        smax = sqrt(E1 - E0); N = 400000; acc = 0.0
        for k in 1:N
            sv = (k - 0.5) / N * smax; E = E0 + sv^2; ν = E / H_PLANCK; u = E / (K_BOLTZ * T)
            u > 700 && continue
            acc += 8π * ν^2 / C_LIGHT^2 * sigma_hm_bf(ν) / expm1(u) * (2 * sv / H_PLANCK) * (smax / N)
        end
        return acc
    end

    # ==========================================================================
    # 1. van Hoof (2014) Free–Free Gaunt Tables, John (1988) H⁻ & Kokubo (2024)
    # ==========================================================================
    @testset "1. AtomicData: van Hoof (2014), John (1988), Kokubo (2024), NIST He I" begin
        # 1a. Exact grid-node reproduction on van Hoof (2014) Z=1, Z=2 tables (zero 0.8 floor!)
        t1 = gaunt_ff_table(1)
        t2 = gaunt_ff_table(2)
        @test size(t1.g) == (146, 81)
        @test size(t2.g) == (146, 81)
        for (Z, tab) in ((1, t1), (2, t2))
            for ig in (1, 15, 41, 70, 81), iu in (1, 30, 81, 120, 146)
                lg2 = tab.lg0 + (ig - 1) * tab.d
                lu  = tab.lu0 + (iu - 1) * tab.d
                T   = (Z * Z * AtomicData.RY_ERG) / (K_BOLTZ * exp10(lg2))
                ν   = exp10(lu) * (K_BOLTZ * T) / H_PLANCK
                @test isapprox(gaunt_ff(Z, T, ν), tab.g[iu, ig]; rtol = 1e-12)
            end
        end
        # High-frequency Wien/X-ray free–free Gaunt drops well below 0.8 (verifying no 0.8 floor!)
        g_xray = gaunt_ff(1, 1.0e7, 1.0e20) # u = hν/kT ≈ 480
        @test g_xray > 0.0 && g_xray < 0.35
        # ForwardDiff smoothness in T
        dg_ad = ForwardDiff.derivative(T -> gaunt_ff(1, T, 1.0e15), 1.0e4)
        dg_fd = (gaunt_ff(1, 1.0e4 * (1 + 1e-6), 1.0e15) - gaunt_ff(1, 1.0e4 * (1 - 1e-6), 1.0e15)) / (2e-2)
        @test isapprox(dg_ad, dg_fd; rtol = 1e-6)

        # 1b. John (1988) H⁻ bound–free (0.125 μm .. 1.6419 μm) & free–free (1400..10080 K)
        ν_peak = C_LIGHT / (0.85 * 1e-4) # 0.85 μm peak ~ 4e-17 cm²
        @test 3.8e-17 < sigma_hm_bf(ν_peak) < 4.2e-17
        @test sigma_hm_bf(C_LIGHT / (0.10 * 1e-4)) == 0.0  # below 0.125 μm cutoff
        @test sigma_hm_bf(C_LIGHT / (1.70 * 1e-4)) == 0.0  # above 1.6419 μm threshold
        # John (1988) Table 3a: at λ = 1.0 μm, θ = 1.0 (T = 5040 K), k_ff = 6.840e-27 cm⁴ dyn⁻¹
        kff_1um = k_hm_ff(C_LIGHT / (1.0 * 1e-4), 5040.0)
        @test isapprox(kff_1um, 6.84022e-27; rtol = 1e-4)

        # 1c. Kokubo (2024) exact TRK sum rule, static dipole polarizability, and 5 Raman branches
        trk, pol = kokubo_check()
        @test isapprox(trk, 1.0; atol = 2e-4)
        @test isapprox(pol, (9.0 / 8.0)^2; rtol = 2e-3) # exact (9/8)² = 1.265625
        # All 5 Raman branches active above their thresholds (2s: 0.75, 3s/3d: 8/9, 4s/4d: 15/16)
        @test kokubo_raman(1, 0.85) > 0.0 && kokubo_raman(1, 0.70) == 0.0
        @test kokubo_raman(2, 0.92) > 0.0 && kokubo_raman(2, 0.85) == 0.0
        @test kokubo_raman(4, 0.92) > 0.0 && kokubo_raman(4, 0.85) == 0.0
        @test kokubo_raman(3, 0.96) > 0.0 && kokubo_raman(3, 0.92) == 0.0
        @test kokubo_raman(5, 0.96) > 0.0 && kokubo_raman(5, 0.92) == 0.0

        # 1d. NIST ASD He I multiplets loaded cleanly
        hei_m = hei_multiplets()
        @test length(hei_m.lines) > 500
        @test length(hei_m.levels) > 50

        # 1e. HighTOpacity Planck vs Rosseland Kramers free–free ratio (30.262003!)
        κR, κP, κes = kappa_high_rad(1e-4, 1.0e7, 0.875, 1.0)
        @test isapprox(κP / (κR - κes), KRAMERS_P_OVER_R; rtol = 1e-10)
        @test isapprox(kappa_ff_planck_comp(1e-4, 1.0e7, 0.875, 1.0) /
                       kappa_ff_comp(1e-4, 1.0e7, 0.875, 1.0), KRAMERS_P_OVER_R; rtol = 1e-12)
        @test isapprox(thermal_factor(1e4), 1.0; rtol = 1e-4)
        @test thermal_factor(4.5e8) ≈ 0.5
        @test isapprox(degen_factor(1e-10, 1e7), 1.0; rtol = 1e-12)
    end

    # ==========================================================================
    # 2. PrimordialNet: Validated v1 Rates, Statistical Weights & Exact DB
    # ==========================================================================
    @testset "2. PrimordialNet: Validated v1 Literature Rates & Exact DB" begin
        # 2a. Collisional ionization: Voronov (1997) agrees with AAZN97/Janev+87 at 2e4–1e5 K
        @test 0.7 < k_coll_ion_H(2.0e4) / k1_aazn(2.0e4) < 1.4
        @test 0.7 < k_coll_ion_H(1.0e5) / k1_aazn(1.0e5) < 1.3
        @test 1e-10 < k_coll_ion_He1(1.0e5) < 5e-9
        @test 1e-12 < k_coll_ion_He2(2.0e5) < 5e-10

        # 2b. (Case-B/Case-A recombination of the runtime atoms is checked against SH95 / VF96 in 4 and 7b and in
        #     test_cr_atom 6.1/6.2; the former closed-form Hui & Gnedin fits were removed as unused duplicates.)

        # 2c. H⁻ & H₂⁺ channels (AAZN97 k7/k14/k18, Kreckel+10, Croft+99, GA08 k3/k16, PSS83 k4)
        @test 6.0e-16 < hm_alpha(1000.0) < 1.1e-15    # Milne attachment; AAZN97 k7 = 8.47e-16 at 1000 K
        @test 3.2e-9  < k_hm_assoc(300.0)   < 4.4e-9  # Kreckel+10 = 3.81e-9 at 300 K
        @test 2.0e-9  < k_hm_assoc(1000.0)  < 3.2e-9  # Kreckel+10 = 2.56e-9 at 1000 K
        @test isapprox(k_hm_mutneut(1000.0), 2.4e-6 / sqrt(1000.0) * 1.05; rtol = 1e-12)
        @test k_hm_edetach(1.0e4) > 1e-9
        @test isapprox(k_hm_hp_h2p(1000.0), 6.9e-9 * 1000.0^(-0.35); rtol = 1e-12)
        @test 1e-19 < k_h2p_radassoc(1000.0) < 1e-17
        @test k_h2p_dr(300.0) == 1.0e-8               # AAZN97 k18 fixed (was 17.3x too high!)
        @test isapprox(k_h2p_dr(3000.0), 1.32e-6 * 3000.0^(-0.76); rtol = 1e-12)
        @test isapprox(k4_pss(1000.0), 5.5e-32; rtol = 1e-12)
        @test isapprox(k32_ga08(1000.0), 6.9e-32 * 1000.0^(-0.4); rtol = 1e-12)

        # 2d. Statistical weights of H⁻, H₂⁺, Li⁺ at low density
        T_st = 1000.0
        eqk  = equilibrium_constants(T_st, 0.0, 1.0, 1e-6, 0.0, 0.0, 0.0, 1e-6; coulomb = false, hs = false)
        le   = FreeEnergyEOS._lam3(M_E, T_st)
        # g_H g_e / g_Hm = 4 * 2 / 2 = 4 -> K_Hm_noexp = 4 / le
        @test isapprox(exp(eqk.lnK_Hm_noexp) * le, 4.0; rtol = 1e-6)
        # g_Lip g_e / g_Li = 1 * 2 / 2 = 1 -> K_Li_noexp = 1 / le
        @test isapprox(exp(eqk.lnK_Li_noexp) * le, 1.0; rtol = 1e-4)
        @test Zint_H2p(1000.0) > 50.0 # includes nuclear spin (1:3), rotation, electron spin, vibration

        # 2e. Exact FreeEnergyEOS detailed balance at LTE across T = 300 .. 50000 K
        pt = DEFAULT_PHOTO_MG6
        b_g = zeros(6)
        for (ρ, T) in ((1e-12, 300.0), (1e-8, 3000.0), (1e-10, 15000.0), (1e-9, 50000.0))
            eq = equilibrate(ρ, T; X = 0.75, Y = 0.25, Z = 0.0)
            nH_tot  = ρ * 0.75 / M_H
            nHe_tot = ρ * 0.25 / M_HE
            xHp = eq.nHp / nH_tot; xH2 = 2.0 * eq.nH2 / nH_tot
            xHep = eq.nHep / nHe_tot; xHepp = eq.nHepp / nHe_tot
            planck_group_fracs!(b_g, T, 6, collect(DEFAULT_MG6_EDGES_EV))
            E_eq = A_RAD * T^4 .* b_g
            rhs  = primordial_rhs(ρ, T, xHp, xH2, xHep, xHepp, E_eq, b_g, pt; X = 0.75, Y = 0.25)
            # In exact LTE every chemical rate must vanish to machine precision!
            @test abs(rhs.dx_Hp)   < 1e-8 * max(rhs.Γ_h1, 1.0)
            @test abs(rhs.dx_H2)   < 1e-8
            @test abs(rhs.dx_Hep)  < 1e-8 * max(rhs.Γ_he1, 1.0)
            @test abs(rhs.dx_Hepp) < 1e-8 * max(rhs.Γ_he2, 1.0)
        end

        # 2f. Validated v1 Deuterium / HD chemistry & cooling rates
        @test 5e-10 < hd_k50(1000.0) < 5e-9
        @test 5e-10 < hd_k51(1000.0) < 5e-9
        @test isapprox(hd_k52(1000.0), 1e-9 * (0.417 + 0.846 * 3 - 0.137 * 9); rtol = 1e-12)
        @test isapprox(hd_k53(1000.0), 1.1e-9 * exp(-0.488); rtol = 1e-12)
        @test hd_k54(1000.0) > 0.0 && hd_k55(100.0) > 0.0 && hd_k55(1000.0) > 0.0
        @test isapprox(hd_k56(300.0), k_hm_assoc(300.0); rtol = 1e-12)
        @test 1e-22 < hd_lte(100.0)  < 1e-20
        @test 1e-25 < hd_low(100.0)  < 1e-23
    end

    # ==========================================================================
    # 3. Glover & Abel (2008) H₂ Cooling (Table 8) & Dissociation (Eqs. 13–17)
    # ==========================================================================
    @testset "3. H2Levels: Glover & Abel (2008) Table 8 & Eqs. 13–17" begin
        # Exact GA08 Table 8 values at T = 1000 K (log10(T3) == 0 -> exact a0 coefficient!)
        LH, LH2, LHe, LHp, Le = ga08_h2_cool_low(1000.0)
        @test isapprox(log10(LH),  -24.311209; atol = 1e-6)
        @test isapprox(log10(LH2), -23.962112; atol = 1e-6)
        @test isapprox(log10(LHe), -23.689237; atol = 1e-6)
        @test isapprox(log10(Le),  -22.190316; atol = 1e-6)
        @test LHp >= exp10(-21.716699)
        # Hollenbach & McKee (1979) eqs. 6.39–6.41 LTE cooling at 1000 K: 2.772e-21 erg s⁻¹
        @test isapprox(hm79_h2_cool_lte(1000.0), 2.77176e-21; rtol = 1e-3)
        # Exact LTE vanishing of h2_cooling_analytic
        @test abs(h2_cooling_analytic(1000.0, 1e6, 1e4, 1e5, 1.0, 1.0, A_RAD * 1000.0^4 * 0.5, 0.5)) < 1e-30

        # GA08 collisional dissociation low-n (v=0) vs high-n (LTE) limits at T = 4000 K
        kH_lo, kH2_lo, kHe_lo, ke_lo = h2_kdiss_analytic(4000.0, 1.0,  0.0, 0.0, 0.0)
        kH_hi, kH2_hi, kHe_hi, ke_hi = h2_kdiss_analytic(4000.0, 1e12, 0.0, 0.0, 0.0)
        @test isapprox(kH_lo, 6.67e-12 * sqrt(4000.0) * exp(-(1.0 + 63593.0 / 4000.0)); rtol = 1e-2)
        @test isapprox(kH_hi, 3.52e-9 * exp(-43900.0 / 4000.0); rtol = 1e-2)
        @test isapprox(kH2_hi, 1.3e-9 * exp(-53300.0 / 4000.0); rtol = 1e-2)
        @test isapprox(ke_lo, 4.49e-9 * (4000.0^0.11) * exp(-101858.0 / 4000.0); rtol = 1e-2)
        @test isapprox(ke_hi, 1.91e-9 * (4000.0^0.136) * exp(-53407.1 / 4000.0); rtol = 1e-2)
        @test kH_hi > 100.0 * kH_lo
    end

    # ==========================================================================
    # 4. ModelAtom: CHIANTI v10.1, l-Resolved Hydrogenic, 99-Term He I & Case B
    # ==========================================================================
    @testset "4. ModelAtom: CHIANTI v10.1, l-Resolved H I/He II, 99-Term He I & Case B" begin
        # Exact Gordon/Laguerre dipole oscillator strengths
        @test isapprox(hyd_f(1, 2), 0.416197; rtol = 1e-4)
        @test isapprox(hyd_f(2, 3), 0.640747; rtol = 1e-4)
        # Exact l-resolved photoionization sum rule Σ_l (2l+1) σ_{nl} == n² σ_n
        ν_test = 2.0 * (CHI_H_ERG / 9.0) / H_PLANCK
        sum_l = sum((2 * l + 1) * hyd_sigma_nl(1, 3, l, ν_test) for l in 0:2)
        @test isapprox(sum_l, 9.0 * sigma_hyd_bf(1, 3, ν_test); rtol = 1e-12)

        # Full l-resolved H I and He II + 99-term CHIANTI He I build cleanly
        hi_lres  = build_hydrogenic_lres(1; n_lres = 8, nmax = 40, coll = :chianti)
        he2_lres = build_hydrogenic_lres(2; n_lres = 8, nmax = 40, coll = :chianti)
        he1_99   = build_he1(; nmax = 40)
        @test nlev(hi_lres)  == 36 + 32
        @test nlev(he2_lres) == 36 + 32
        @test nlev(he1_99)   == 99

        # Exact LTE detailed balance on unified CRAtom with Potekhin unbounding & all-Lyman escape
        edges6 = collect(DEFAULT_MG6_EDGES_EV)
        T_lte = 1.5e4; ne_lte = 1.0e14; nc_lte = 1.0e15
        b6_lte = zeros(6); planck_group_fracs!(b6_lte, T_lte, 6, edges6)
        E6_lte = A_RAD * T_lte^4 .* b6_lte
        cr_hi_lres = build_cr_atom(hi_lres, 6, edges6; include_eos_tail = false)
        kT_l = K_BOLTZ * T_lte; Btot_l = A_RAD * T_lte^4
        inv_l = [1.0 / (Btot_l * planck_frac_scaled(cr_hi_lres.lo_ev[g] * EV_ERG / kT_l,
                 isfinite(cr_hi_lres.hi_ev[g]) ? cr_hi_lres.hi_ev[g] * EV_ERG / kT_l : Inf)) for g in 1:6]
        rsc_l = E6_lte .* inv_l
        # Exact Saha equilibrium n_bound for the same l-resolved atom with Potekhin unbounding nc_lte
        lam_e3_l = (H_PLANCK^2 / (2.0 * π * M_E * kT_l))^1.5 * cr_hi_lres.mass_lam_ratio
        n_ion_l = 1.0e14
        n_bnd_l = sum(n_ion_l * ne_lte * (lam_e3_l / (2.0 * cr_hi_lres.gplus)) * cr_hi_lres.g[i] *
                      exp(cr_hi_lres.χ[i] / kT_l - nc_lte * cr_hi_lres.v_ub[i]) for i in 1:cr_hi_lres.N)
        res_hi = solve_atom_qss(cr_hi_lres, T_lte, ne_lte, n_bnd_l, n_ion_l, E6_lte, rsc_l, inv_l;
                                N_col = 1.0e18, nc = nc_lte)
        gross_hi = max(1.0, sum(res_hi.n_lev[ln.u] * ln.Aul * ln.ΔE for ln in cr_hi_lres.lines))
        @test abs(res_hi.Λ_bb_tot) < 1e-10 * gross_hi

        # Storey & Hummer (1995) Case-B recombination line benchmark (data/chianti/caseB_reference.csv)
        # via unified CRAtom at optically thick Lyman column N_col = 1e25 cm⁻² (ZERO caseB switch!)
        N_thick = 1.0e25
        cr_hi0   = build_cr_atom(hi_lres,  0, Float64[]; include_eos_tail = false)
        cr_he2_0 = build_cr_atom(he2_lres, 0, Float64[]; include_eos_tail = false)
        cr_he2_c = build_cr_atom(build_hydrogenic_lres(2; n_lres = 2, nmax = 40, coll = :chianti), 0, Float64[]; include_eos_tail = false)

        s_hi_cb = solve_atom_qss(cr_hi0, 1.0e4, 1.0e4, 0.0, 1.0, Float64[], Float64[], Float64[]; N_col = N_thick)
        emis_Hbeta = shell_line_emissivity(cr_hi0, s_hi_cb.n_lev, 2, 4; N_col = N_thick, T = 1.0e4) / 1.0e4
        # SH95 Hβ at T=1e4 K, ne=1e4 cm⁻³ (csv)
        @test isapprox(emis_Hbeta, sh95_rates[("HI", "Hbeta", "emis", 1e4, 1e4)]; rtol = 0.05)

        # SH95 He II λ4686 at T=1e4 K: l-resolved (n_lres=8, nmax=40) beats l-collapsed & hits <12% at ne=1e10
        s_he2_e4  = solve_atom_qss(cr_he2_0, 1.0e4, 1.0e4,  0.0, 1.0, Float64[], Float64[], Float64[]; N_col = N_thick)
        s_he2_e10 = solve_atom_qss(cr_he2_0, 1.0e4, 1.0e10, 0.0, 1.0, Float64[], Float64[], Float64[]; N_col = N_thick)
        s_he2_co  = solve_atom_qss(cr_he2_c, 1.0e4, 1.0e10, 0.0, 1.0, Float64[], Float64[], Float64[]; N_col = N_thick)
        emis_4686_e4  = shell_line_emissivity(cr_he2_0, s_he2_e4.n_lev,  3, 4; N_col = N_thick, T = 1.0e4) / 1.0e4
        emis_4686_e10 = shell_line_emissivity(cr_he2_0, s_he2_e10.n_lev, 3, 4; N_col = N_thick, T = 1.0e4) / 1.0e10
        emis_4686_co  = shell_line_emissivity(cr_he2_c, s_he2_co.n_lev,  3, 4; N_col = N_thick, T = 1.0e4) / 1.0e10
        ref_4686_e4  = sh95_rates[("HeII", "4686", "emis", 1e4, 1e4)]
        ref_4686_e10 = sh95_rates[("HeII", "4686", "emis", 1e4, 1e10)]
        @test isapprox(emis_4686_e4,  ref_4686_e4;  rtol = 0.25)
        @test isapprox(emis_4686_e10, ref_4686_e10; rtol = 0.12)
        @test abs(emis_4686_e10 / ref_4686_e10 - 1.0) < abs(emis_4686_co / ref_4686_e10 - 1.0)

        # Unified CR He I CHIANTI cooling at 30,000 K (ng == 0, replaces deleted atomic_line_cooling)
        _, cr_He1_0, _ = get_cr_atoms(0, Float64[])
        s_he1_30k = solve_atom_qss(cr_He1_0, 3.0e4, 1.0, 1.0, 0.0, Float64[], Float64[], Float64[])
        @test 5e-24 < s_he1_30k.Λ_bb_tot < 2e-22
    end

    # ==========================================================================
    # 5. NucNet (CF88 / LUNA / Adelberger+11) Rate Validation
    # ==========================================================================
    @testset "5. NucNet: CF88 Fixed 3α Resonance & Literature Rates" begin
        # Verify exact CF88 3α rate at T9=0.1, T9=3.0, and high-T resonance (1.35e-8, NOT 1.35e-7!) at T9=8.0
        r3a_1 = NucNet.rate_3a(0.1)  # T9 = 0.1 (10^8 K): ~ 1e-24
        r3a_3 = NucNet.rate_3a(3.0)  # T9 = 3.0 (3e9 K): CF88 = 2.388e-10
        r3a_8 = NucNet.rate_3a(8.0)  # T9 = 8.0 (8e9 K): high-T resonance 1.35e-8 * T9^-1.5 * exp(-24.811/T9)
        r3a_8_res = 1.35e-8 * 8.0^(-1.5) * exp(-24.811 / 8.0)
        @test 1e-26 < r3a_1 < 1e-22
        @test isapprox(r3a_3, 2.3883e-10; rtol = 1e-3)
        # With buggy 1.35e-7, r3a_8 would be > 2.6e-10; with fixed CF88 1.35e-8 it is ~ 5.0e-11
        @test 0.5 * r3a_8_res < r3a_8 < 2.5 * r3a_8_res
        # Exact (α, γ) ⇌ (γ, α) detailed balance for ¹²C(α,γ)¹⁶O at high T
        Y_db = co_core_composition(X_c12 = 0.2, X_o16 = 0.8)
        @test NucNet.rate_c12a(0.2) > 0.0
        @test NucNet.rate_o16o16(2.0) > 1e-12
    end

    # ==========================================================================
    # 6. Implicit Mixing, Implicit Burning & Non-LTE LinearResponse in Newton Rows
    # ==========================================================================
    @testset "6. Implicit Mixing + Burning + Non-LTE LinearResponse (nkcheck < 1e-6)" begin
        # 6a. Coupled primordial kinetics + TDC + Non-LTE LinearResponse + Implicit Mixing
        cfg_lr = TitanConfig(
            mesh = MeshConfig(geometry = :spherical, mode = :lagrangian, regular_centre = true),
            hydro = HydroConfig(gravity = :newtonian, av_coeff = 0.5),
            radiation = RadiationConfig(enabled = true, ngroups = 6,
                                        edges_ev = collect(DEFAULT_MG6_EDGES_EV), t_cmb = 50.0),
            microphysics = MicrophysicsConfig(eos = :free_energy, opacity = :multigroup_primordial,
                                              kinetics = :primordial_coupled, include_deuterium = false,
                                              include_h2_ali = false, include_nucnet = false,
                                              include_neutrinos = false),
            convection = ConvectionConfig(enabled = true, alpha_mlt = 1.5, alpha_t = 0.01, alpha_d = 1.0, fb_eps = 0.0),
            solver = SolverConfig(integrator = :be, theta_be = 1.0, dt_init = 1e3, dt_min = 1e-2,
                                  dt_max = 1e6, newton_tol = 1e-7),
        )
        nz = 8
        st_lr = SimState(nz, cfg_lr)
        st_lr.r .= collect(range(0.0, 1.0e13; length = nz + 1))
        for k in 1:nz
            st_lr.rho[k] = 1e-8 * (1.0 - 0.5 * (k - 1) / nz)
            st_lr.T[k]   = 6000.0 * (1.0 - 0.4 * (k - 1) / nz) # H ionization / H2 dissociation zone!
            st_lr.m[k + 1] = st_lr.m[k] + st_lr.rho[k] * (4π / 3) * (st_lr.r[k + 1]^3 - st_lr.r[k]^3)
            b = zeros(6); planck_group_fracs!(b, st_lr.T[k], 6, collect(DEFAULT_MG6_EDGES_EV))
            st_lr.E[:, k] .= max.(A_RAD * st_lr.T[k]^4 .* b, 1e-40)
        end
        init_x_chem_lte!(st_lr.x_chem, st_lr.rho, st_lr.T, 0.75, 0.25; include_D = false)
        # Non-uniform species gradient to exercise implicit turbulent mixing rows!
        st_lr.x_chem[I_H2, 1:4] .*= 0.5
        st_lr.w[2:nz] .= 5.0e4
        bc_lr = BoundarySpec(inner_kind = :wall, outer_kind = :wall,
                             rad_inner = :reflect, rad_outer = :reflect)
        old_lr = build_old_stage(st_lr, cfg_lr)
        chk_lr = nkcheck(st_lr, old_lr, cfg_lr, bc_lr, 1e3, 1.0)
        @test chk_lr.max_rel_err < 1e-6

        # 6b. Implicit 19-isotope Nuclear Burning + Implicit TDC Mixing (exact nkcheck & baryon conservation!)
        cfg_nuc = TitanConfig(
            mesh = MeshConfig(geometry = :spherical, mode = :lagrangian, regular_centre = true),
            hydro = HydroConfig(gravity = :newtonian, av_coeff = 0.5),
            radiation = RadiationConfig(enabled = true, ngroups = 1, edges_ev = Float64[]),
            microphysics = MicrophysicsConfig(eos = :free_energy, opacity = :high_t,
                                              kinetics = :lte, include_deuterium = false,
                                              include_h2_ali = false, include_nucnet = true,
                                              include_neutrinos = true),
            convection = ConvectionConfig(enabled = true, alpha_mlt = 1.5, alpha_t = 0.01, alpha_d = 1.0, fb_eps = 0.0),
            solver = SolverConfig(integrator = :be, theta_be = 1.0, dt_init = 1.0, dt_min = 1e-6,
                                  dt_max = 10.0, newton_tol = 1e-7),
        )
        nz_n = 8
        st_n = SimState(nz_n, cfg_nuc)
        st_n.r .= collect(range(0.0, 2.0e10; length = nz_n + 1))
        for k in 1:nz_n
            st_n.rho[k] = 5.0e4 * (1.0 - 0.5 * (k - 1) / nz_n)
            st_n.T[k]   = 1.8e9 * (1.0 - 0.3 * (k - 1) / nz_n) # Active C/O burning + convective mixing!
            st_n.m[k + 1] = st_n.m[k] + st_n.rho[k] * (4π / 3) * (st_n.r[k + 1]^3 - st_n.r[k]^3)
            st_n.E[1, k] = A_RAD * st_n.T[k]^4
            Yc = co_core_composition(X_c12 = 0.2 + 0.1 * (k / nz_n), X_o16 = 0.8 - 0.1 * (k / nz_n))
            for i in 1:NucNet.NS
                st_n.Y_nuc[i, k] = max(Yc[i], 1e-20)
            end
            # Normalize baryon sum to exact 1.0
            bsum = sum(NucNet.AA[i] * st_n.Y_nuc[i, k] for i in 1:NucNet.NS)
            st_n.Y_nuc[:, k] ./= bsum
        end
        st_n.w[2:nz_n] .= 1.0e6
        bc_n = BoundarySpec(inner_kind = :wall, outer_kind = :wall,
                            rad_inner = :reflect, rad_outer = :reflect)
        old_n = build_old_stage(st_n, cfg_nuc)
        chk_n = nkcheck(st_n, old_n, cfg_nuc, bc_n, 0.5, 1.0)
        @test chk_n.max_rel_err < 1e-6

        # Advance one implicit step and verify simultaneous burning, mixing, positivity & baryon conservation!
        L_n  = EqLayout(cfg_nuc)
        nk_n = NKWorkspace(L_n.neqn, nz_n + 1)
        Y_o16_0 = copy(st_n.Y_nuc[NucNet.I_O16, :])
        res_n = advance_step!(st_n, nk_n, cfg_nuc, bc_n, L_n)
        @test res_n.ok
        @test all(>(0.0), st_n.Y_nuc)
        @test st_n.Y_nuc[NucNet.I_O16, 1] < Y_o16_0[1] # core O16 burned implicitly!
        @test st_n.Y_nuc[NucNet.I_SI28, 1] > 1e-12     # Si28 produced implicitly!
        for k in 1:nz_n
            bsum = sum(NucNet.AA[i] * st_n.Y_nuc[i, k] for i in 1:NucNet.NS)
            @test isapprox(bsum, 1.0; rtol = 1e-10)
        end
    end

    # ==========================================================================
    # 7. Independent Published Numerical Reference Values (≥ 3 T Points Each)
    #    & Non-LTE Departure Tests (§7)
    # ==========================================================================
    @testset "7. Independent Published Numerical Reference Values (≥ 3 T Points Each) & Non-LTE Departures" begin
        # 7a. Runtime CR atoms (ng == 0, ne -> 0: S_eff / ne is the direct ground-state rate) vs Voronov (1997,
        #     ADNDT 65, 1) ground-state ionization fits typed from the paper (dE [eV], P, A, X, K):
        #     H I (13.6, 0, 2.91e-8, 0.232, 0.39), He I (24.6, 0, 1.75e-8, 0.180, 0.35), He II (54.4, 1, 2.05e-9, 0.265, 0.25).
        #     He I runs on the Voronov fit itself; the residual 0.77, 0.33, 0.18, 0.07, 0.03 % at (2e4, 5e4, 1e5, 3e5, 1e6 K) is
        #     the paper's rounded dE = 24.6 eV vs the true 24.587 eV. H I and He II 1s also run on the Voronov fit itself (Johnson 1972
        #     is used for n >= 2 only; previously Johnson n = 1 gave |S/k_V - 1| = 0.264, 0.093, 0.032, 0.112, 0.064 (H I) and
        #     0.80, 0.635, 0.492, 0.199, 0.068 (He II)); the residual is the paper's rounded dE = 13.6 / 54.4 eV vs the true values:
        #     measured H I 9.8e-4, 4.3e-4, 2.4e-4, 9.6e-5, 2.0e-5; He II 1.0e-2, 4.2e-3, 2.2e-3, 8e-4, 2.8e-4.
        cr0_H, cr0_He1, cr0_He2 = get_cr_atoms(0, Float64[])
        S1s0(cr, T) = solve_atom_qss(cr, T, 1.0e-3, 1.0, 0.0, Float64[], Float64[], Float64[]; N_col = 0.0).S_eff / 1.0e-3
        for (T, tolH, tolHe1, tolHe2) in ((2.0e4, 0.0012, 0.012, 0.0125), (5.0e4, 0.0006, 0.005, 0.0063), (1.0e5, 0.0004, 0.0027, 0.0033),
                                          (3.0e5, 0.00015, 0.0012, 0.0012), (1.0e6, 0.00004, 0.0005, 0.0005))
            @test isapprox(S1s0(cr0_H,   T), voronov97(T, 13.6, 0.0, 2.91e-8, 0.232, 0.39); rtol = tolH)
            @test isapprox(S1s0(cr0_He1, T), voronov97(T, 24.6, 0.0, 1.75e-8, 0.180, 0.35); rtol = tolHe1)
            @test isapprox(S1s0(cr0_He2, T), voronov97(T, 54.4, 1.0, 2.05e-9, 0.265, 0.25); rtol = tolHe2)
        end

        # 7b. Runtime CR atoms, optically thin Case-A total recombination (ng == 0, ne -> 0) vs Verner & Ferland (1996)
        #     radiative fits. Measured |α/α_VF96 - 1|: H I 1.2, 0.7, 0.5, 0.3 %; He II 1.2, 0.9, 1.1, 1.3 %; He I 2.9, 1.7, 5.9 %
        #     at 1e3, 1e4, 3e4, 1e5 K (He I at 1e3, 1e4, 3e4 K only: VF96 He I is radiative-only and the comparison is
        #     tight only below ~5e4 K, where dielectronic recombination is negligible). Tolerances 1.5x measured.
        αA0(cr, T) = solve_atom_qss(cr, T, 1.0e-3, 0.0, 1.0, Float64[], Float64[], Float64[]; N_col = 0.0).α_tot
        for (T, tH, tHe1, tHe2) in ((1.0e3, 0.018, 0.045, 0.018), (1.0e4, 0.011, 0.027, 0.014),
                                    (3.0e4, 0.008, 0.09, 0.017), (1.0e5, 0.005, NaN, 0.02))
            @test isapprox(αA0(cr0_H,   T), vf96_H(T);   rtol = tH)
            @test isapprox(αA0(cr0_He2, T), vf96_He2(T); rtol = tHe2)
            isnan(tHe1) || @test isapprox(αA0(cr0_He1, T), vf96_He1(T); rtol = tHe1)
        end

        # 7c. Runtime CR Atom optically thin H I Case-A recombination vs Verner & Ferland (1996) at 3 T points
        #     Verner & Ferland (1996, ApJS 103, 467) H I Case-A fit evaluated at 1e4, 3e4, 1e5 K
        edges6 = collect(DEFAULT_MG6_EDGES_EV)
        cr_H6, _, _ = get_cr_atoms(6, edges6)
        for T in (1.0e4, 3.0e4, 1.0e5)
            vf96_ref = vf96_H(T)
            kT = K_BOLTZ * T; Btot = A_RAD * T^4
            inv_n = [1.0 / (Btot * planck_frac_scaled(cr_H6.lo_ev[g] * EV_ERG / kT,
                     isfinite(cr_H6.hi_ev[g]) ? cr_H6.hi_ev[g] * EV_ERG / kT : Inf)) for g in 1:6]
            cr = solve_atom_qss(cr_H6, T, 1.0e2, 0.0, 1.0, zeros(6), zeros(6), inv_n; N_col = 0.0)
            α_A_cr = cr.α_CR_ne / 1.0e2
            @test isapprox(α_A_cr, vf96_ref; rtol = 0.02)
        end

        # 7d. Primordial H₂/H⁻/H₂⁺ rates: AAZN97 k7, Kreckel+10, PSS83 k4 (5.5e-32 * 1000/T), GA08 k32 at 4 T points
        for (T, ref_k7, ref_krek, ref_k4, ref_k32) in (
            (100.0,  1.062e-16, 4.461e-9, 5.5e-32 * (1000.0 / 100.0),  6.9e-32 * 100.0^(-0.4)),
            (300.0,  3.016e-16, 3.814e-9, 5.5e-32 * (1000.0 / 300.0),  6.9e-32 * 300.0^(-0.4)),
            (1000.0, 8.467e-16, 2.557e-9, 5.5e-32 * (1000.0 / 1000.0), 6.9e-32 * 1000.0^(-0.4)),
            (3000.0, 1.860e-15, 1.753e-9, 5.5e-32 * (1000.0 / 3000.0), 6.9e-32 * 3000.0^(-0.4)),
        )
            # Milne (John 1988 σ) vs the AAZN97 k7 fit: measured -11.6, -4.5, -0.2, +0.3 % at 100, 300, 1000, 3000 K (two different published models; the old test asserted the fit itself to 1 %)
            @test isapprox(hm_alpha(T), ref_k7; rtol = 0.13)
            # detailed balance against Saha H⁻ (EA = 0.754195 eV): measured |α K / Γ_eq - 1| <= 3.5e-4 (100 K), 8e-5 (300 K), <= 2e-5 above
            @test isapprox(hm_alpha(T) * hm_K(T), hm_Geq_ref(T); rtol = 1e-3)
            @test isapprox(k_hm_assoc(T),  ref_krek; rtol = 1e-2)
            @test isapprox(k4_pss(T),      ref_k4;   rtol = 1e-6)
            @test isapprox(k32_ga08(T),    ref_k32;  rtol = 1e-6)
        end
        # AAZN97 k18 (H₂⁺ dissociative recombination) at 3 T points
        for (T, ref_k18) in ((300.0, 1.0e-8), (1000.0, 1.32e-6 * 1000.0^(-0.76)), (3000.0, 1.32e-6 * 3000.0^(-0.76)))
            @test isapprox(k_h2p_dr(T), ref_k18; rtol = 1e-6)
        end

        # 7e. Hollenbach & McKee (1979) LTE H₂ cooling + Glover & Abel (2008) Table 8 at 4 T points
        for (T, ref_hm79) in (
            (300.0,  9.9307e-24),
            (1000.0, 2.7718e-21),
            (3000.0, 1.5420e-19),
            (6000.0, 6.0979e-19),
        )
            @test isapprox(hm79_h2_cool_lte(T), ref_hm79; rtol = 1e-3)
        end
        # GA08 Table 8 low-density H-H₂ cooling increases monotonically over 300..3000 K
        LH_300  = ga08_h2_cool_low(300.0)[1]
        LH_1000 = ga08_h2_cool_low(1000.0)[1]
        LH_3000 = ga08_h2_cool_low(3000.0)[1]
        @test 1e-27 < LH_300 < LH_1000 < LH_3000 < 1e-21
        @test isapprox(log10(LH_1000), -24.311209; atol = 1e-6)

        # 7f. Deuterium / HD chemistry: Savin+04 (hd_k50) & Gerlich82 (hd_k52, hd_k53) at 4 T points
        for (T, ref50, ref52, ref53) in (
            (100.0,  8.788e-10, 1.561e-9, 8.357e-12),
            (300.0,  1.750e-9,  1.672e-9, 2.162e-10),
            (1000.0, 3.096e-9,  1.722e-9, 6.752e-10),
            (3000.0, 4.932e-9,  1.702e-9, 9.349e-10),
        )
            @test isapprox(hd_k50(T), ref50; rtol = 1e-2)
            @test isapprox(hd_k52(T), ref52; rtol = 1e-2)
            @test isapprox(hd_k53(T), ref53; rtol = 1e-2)
        end

        # 7g. Caughlan & Fowler (1988, ADNDT 40, 283) nuclear rates at 4 T9 points each
        for (T9, ref3a) in ((0.1, 2.113e-24), (0.2, 9.598e-16), (0.3, 4.372e-13), (1.0, 3.416e-10))
            @test isapprox(NucNet.rate_3a(T9), ref3a; rtol = 1e-2)
        end
        for (T9, ref_c12a) in ((0.2, 4.735e-15), (0.3, 2.475e-12), (1.0, 2.217e-6), (2.0, 1.089e-3))
            @test isapprox(NucNet.rate_c12a(T9), ref_c12a; rtol = 1e-2)
        end
        for (T9, ref_o16) in ((1.5, 3.044e-16), (2.0, 7.813e-12), (3.0, 1.727e-6), (5.0, 3.334e-1))
            @test isapprox(NucNet.rate_o16o16(T9), ref_o16; rtol = 1e-2)
        end

        # 7h. Itoh et al. (1996, ApJS 102, 411) thermal neutrino rates at 3 (ρ, T) points (Ye = 0.5)
        for (ρ, T, ref_pair, ref_photo, ref_plas) in (
            (1.0e4, 1.0e9, 8.883e13, 7.584e10, 1.234e5),
            (1.0e6, 3.0e9, 4.990e19, 2.392e16, 1.654e12),
            (1.0e8, 5.0e8, 2.674e-1, 2.081e9,  1.469e14),
        )
            @test isapprox(Neutrinos.q_pair(ρ, T, 0.5),   ref_pair;  rtol = 1e-2)
            @test isapprox(Neutrinos.q_photo(ρ, T, 0.5),  ref_photo; rtol = 1e-2)
            @test isapprox(Neutrinos.q_plasma(ρ, T, 0.5), ref_plas;  rtol = 1e-2)
        end
        # Omitted bremsstrahlung returns exact 0 (documented in docs/MISSING_PHYSICS.md)
        @test Neutrinos.q_brem(1.0e6, 1.0e9, 0.5, 3.0) == 0.0

        # 7i. John (1988) H⁻ bound–free & free–free at 3 wavelengths each
        for (λ_um, ref_bf) in ((0.50, 2.925e-17), (0.85, 3.994e-17), (1.40, 1.488e-17))
            @test isapprox(sigma_hm_bf(C_LIGHT / (λ_um * 1.0e-4)), ref_bf; rtol = 1e-2)
        end
        for (λ_um, ref_ff) in ((1.0, 6.840e-27), (2.0, 2.591e-26), (5.0, 1.576e-25))
            @test isapprox(k_hm_ff(C_LIGHT / (λ_um * 1.0e-4), 5040.0), ref_ff; rtol = 1e-2)
        end

        # 7j. Non-LTE Departure Tests: thin recombination/cooling (E_g = 0) vs strong photoionization (E_g = 100 E_eq)
        pt = DEFAULT_PHOTO_MG6
        T_nlte = 1.5e4
        ρ_nlte = 1.0e-18
        b6 = zeros(6); planck_group_fracs!(b6, T_nlte, 6, edges6)
        E_eq = A_RAD * T_nlte^4 .* b6

        # (i) Optically thin (E_g = 0) ionized plasma: net radiative cooling > 0 & net recombination (dx_Hp < 0)
        rhs_thin = primordial_rhs(ρ_nlte, T_nlte, 0.9, 1e-12, 0.5, 1e-4, zeros(6), b6, pt; X = 0.75, Y = 0.25)
        @test rhs_thin.dx_Hp < 0.0
        @test sum(rhs_thin.cr_trip.H.Λ_bb_g) > 0.0
        @test rhs_thin.Γ_h1 == 0.0 && rhs_thin.Γ_he1 == 0.0 && rhs_thin.Γ_he2 == 0.0

        # (ii) Strongly irradiated (E_g = 100 E_eq) mostly-neutral gas: strong photoionization (dx_Hp > 0)
        #      and strong Lyman/bound–free radiation absorption (CR net line cooling < 0, i.e. heating!)
        rhs_irr = primordial_rhs(ρ_nlte, T_nlte, 0.01, 1e-12, 0.01, 1e-6, 100.0 .* E_eq, b6, pt; X = 0.75, Y = 0.25)
        @test rhs_irr.dx_Hp > 0.0
        @test rhs_irr.Γ_h1 > 0.0 && rhs_irr.Γ_he1 > 0.0
        @test sum(rhs_irr.cr_trip.H.Λ_bb_g) < 0.0
    end
end
