using Test
using LinearAlgebra
using ForwardDiff
using Titan
using Titan.Constants
using Titan.Config
using Titan.State
using Titan.FreeEnergyEOS
using Titan.MultigroupRad
using Titan.LyaPressure
using Titan.ModelAtom
using Titan.PrimordialNet
using Titan.MultigroupOpacity
using Titan.Residuals
using Titan.EnergyLedger
using Titan.NewtonKrylov
using Titan.Trbdf2

# Reference Verner & Ferland (1996, ApJS 103, 467) Case A radiative recombination fit [cm³ s⁻¹]
_vf96_alphaA(T, a, b, T0, T1) = a / (sqrt(T / T0) * (1.0 + sqrt(T / T0))^(1.0 - b) * (1.0 + sqrt(T / T1))^(1.0 + b))
_vf96_H_A(T)   = _vf96_alphaA(T, 7.982e-11, 0.7480, 3.148, 7.036e5)
# He I (He+ + e-): VF96 radiative recombination only (no dielectronic), T1 = 3.676e7 K
_vf96_He1_A(T) = _vf96_alphaA(T, 3.294e-11, 0.6910, 15.54, 3.676e7)
_vf96_He2_A(T) = _vf96_alphaA(T, 1.891e-10, 0.7524, 9.370, 2.774e6)

# Voronov (1997, ADNDT 65, 1) collisional ionization fit [cm³ s⁻¹], dE in eV, U = dE / kT:
# k = A (1 + P √U) / (X + U) U^K exp(-U)   (parameters typed from the paper's table)
_voronov97(T, dE_eV, P, A, X, K) = (U = dE_eV * EV_ERG / (K_BOLTZ * T); A * (1.0 + P * sqrt(U)) / (X + U) * U^K * exp(-U))

# Storey & Hummer (1995, MNRAS 272, 41) Case-B/A reference values from data/chianti/caseB_reference.csv
const SH95_REF = let d = Dict{Tuple{String,String,String,Float64,Float64}, Float64}()
    for line in readlines(joinpath(@__DIR__, "..", "data", "chianti", "caseB_reference.csv"))
        (startswith(line, "#") || startswith(line, "ion,") || isempty(strip(line))) && continue
        parts = split(line, ",")
        parts[7] == "SH95" || continue
        d[(parts[1], parts[2], parts[3], parse(Float64, parts[4]), parse(Float64, parts[5]))] = parse(Float64, parts[6])
    end
    d
end

@testset "Section 6: Unified Multilevel Collisional-Radiative Atomic Model (8 Acceptance Gates)" begin
    edges = collect(DEFAULT_MG6_EDGES_EV)
    cr_H, cr_He1, cr_He2 = get_cr_atoms(6, edges)

    # Helper to compute r_sc_g and inv_norm_g for a given E_g and T
    function _rad_factors(cr::CRAtom, T::Float64, E_g::Vector{Float64})
        kT = K_BOLTZ * T
        Btot = A_RAD * T^4
        r_sc = Vector{Float64}(undef, cr.ng)
        inv_n = Vector{Float64}(undef, cr.ng)
        for g in 1:cr.ng
            xlo = cr.lo_ev[g] * EV_ERG / kT
            xhi = isfinite(cr.hi_ev[g]) ? cr.hi_ev[g] * EV_ERG / kT : Inf
            bs = planck_frac_scaled(xlo, xhi)
            inv_n[g] = 1.0 / (Btot * bs)
            r_sc[g]  = E_g[g] * inv_n[g]
        end
        return r_sc, inv_n
    end

    # ==========================================================================
    # Gate 6.0: ground-state collisional ionization coefficients of the runtime CR atoms
    #           (ng == 0, ne -> 0 so that S_eff / ne is the direct 1s -> continuum rate)
    # ==========================================================================
    @testset "6.0 He II / H I 1s collisional ionization: Voronov (1997) ground state (one rate per reaction)" begin
        cr_H0, cr_He1_0, cr_He2_0 = get_cr_atoms(0, Float64[])
        ne_tiny = 1.0e-3
        S1s(cr, T) = solve_atom_qss(cr, T, ne_tiny, 1.0, 0.0, Float64[], Float64[], Float64[]; N_col = 0.0).S_eff / ne_tiny

        # Coronal limit: the 1s -> continuum rate of the CR atoms IS voronov_ion with the true ionization energy
        # (the same function as the reference k_coll_ion_H / k_coll_ion_He2); measured |S/k - 1| <= 2e-11 (H I), 5e-14 (He II).
        for T in (2.0e4, 5.0e4, 1.0e5, 3.0e5, 1.0e6)
            @test isapprox(S1s(cr_H0,   T), voronov_ion(T, CHI_H_ERG,   VORONOV97_H);   rtol = 1e-9)
            @test isapprox(S1s(cr_He2_0, T), voronov_ion(T, CHI_HE2_ERG, VORONOV97_HE2); rtol = 1e-9)
        end
        # Against the paper-typed fit (dE = 13.6 / 54.4 eV rounded as printed in Voronov 1997); measured
        # |S/k_V - 1| = 9.8e-4 .. 2e-5 (H I), 1.0e-2 .. 2.8e-4 (He II) over 2e4 .. 1e6 K, from the rounding of dE.
        for T in (5.0e4, 1.0e5, 3.0e5, 1.0e6)
            @test abs(S1s(cr_He2_0, T) / _voronov97(T, 54.4, 1.0, 2.05e-9, 0.265, 0.25) - 1.0) < 0.012
            @test abs(S1s(cr_H0,   T) / _voronov97(T, 13.6, 0.0, 2.91e-8, 0.232, 0.39) - 1.0) < 1.2e-3
        end

        # Johnson (1972) hydrogenic Z-scaling law k_Z(T) = Z^-3 k_1(T / Z^2) (identity of the formula; excited shell n = 2).
        for T in (2.0e4, 5.0e4, 2.0e5, 1.0e6)
            @test isapprox(johnson_ion(2, T; Z = 2), johnson_ion(2, T / 4.0; Z = 1) / 8.0; rtol = 1e-12)
        end
    end

    # ==========================================================================
    # Gate 6.1: α_A and α_B vs Verner & Ferland (1996) / Storey & Hummer (1995) over 10²–10⁶ K
    #           (including n = nmax+1 .. 500 Rydberg recombination cascade feed & all-Lyman escape!)
    # ==========================================================================
    @testset "6.1 α_A and α_B vs VF96 / SH95 over 10²–10⁶ K (with n>16 cascade feed)" begin
        E_zero = zeros(6)
        ne_lo  = 1.0e2
        for T in (1e2, 1e3, 1e4, 3e4, 1e5, 1e6)
            r_sc, inv_n = _rad_factors(cr_H, T, E_zero)
            # Optically thin (N_col = 0): Case A total recombination α_tot and Case B excited sum α_B
            sH_A   = solve_atom_qss(cr_H,   T, ne_lo, 0.0, 1.0, E_zero, r_sc, inv_n; N_col = 0.0)
            sHe1_A = solve_atom_qss(cr_He1, T, ne_lo, 0.0, 1.0, E_zero, r_sc, inv_n; N_col = 0.0)
            sHe2_A = solve_atom_qss(cr_He2, T, ne_lo, 0.0, 1.0, E_zero, r_sc, inv_n; N_col = 0.0)
            # With n = 17..500 cascade tail included, H I and He II match VF96 tightly across 10²–10⁶ K!
            tol_H   = (T == 1e2 || T == 1e6) ? 0.06 : 0.03
            tol_He2 = (T == 1e2 || T == 1e6) ? 0.12 : 0.05
            # He I: keep the original regression limits across the
            # quadrature change. VF96 fit a has 2.5% RMS error and
            # contains radiative recombination only.
            tol_He1 = T <= 1e2 ? 0.035 : T <= 1e3 ? 0.045 : T <= 1e4 ? 0.027 : T <= 3e4 ? 0.09 :
                      T >= 1e6 ? 0.35 : 0.15
            @test isapprox(sH_A.α_tot,   _vf96_H_A(T);   rtol = tol_H)
            @test isapprox(sHe2_A.α_tot, _vf96_He2_A(T); rtol = tol_He2)
            @test isapprox(sHe1_A.α_tot, _vf96_He1_A(T); rtol = tol_He1)

            # Case B (excited captures n >= 2) strictly below Case A
            @test 0.0 < sH_A.α_B < sH_A.α_tot
            @test 0.0 < sHe1_A.α_B < sHe1_A.α_tot
            @test 0.0 < sHe2_A.α_B < sHe2_A.α_tot
        end
        # Tight check against SH95 at T = 1e4 K, ne = 1e2 (caseB_reference.csv alphaA, alphaB)
        r_sc4, inv_n4 = _rad_factors(cr_H, 1e4, E_zero)
        sH_4 = solve_atom_qss(cr_H, 1e4, 1e2, 0.0, 1.0, E_zero, r_sc4, inv_n4; N_col = 0.0)
        @test isapprox(sH_4.α_tot, SH95_REF[("HI", "total", "alphaA", 1e4, 1e2)]; rtol = 0.015)
        @test isapprox(sH_4.α_B,   SH95_REF[("HI", "total", "alphaB", 1e4, 1e2)]; rtol = 0.020)

        # Zero-group (ng == 0) unified CR atom reproduces ng = 6 (E_g = 0) to machine precision!
        cr_H0, cr_He1_0, cr_He2_0 = get_cr_atoms(0, Float64[])
        sH_0   = solve_atom_qss(cr_H0,   1e4, 1e2, 1.0, 1.0, Float64[], Float64[], Float64[]; N_col = 1e16)
        sH_6   = solve_atom_qss(cr_H,    1e4, 1e2, 1.0, 1.0, E_zero, r_sc4, inv_n4; N_col = 1e16)
        @test isapprox(sH_0.α_tot,    sH_6.α_tot;    rtol = 1e-12)
        @test isapprox(sH_0.α_B,      sH_6.α_B;      rtol = 1e-12)
        @test isapprox(sH_0.S_eff,    sH_6.S_eff;    rtol = 1e-12)
        @test isapprox(sH_0.α_eff_ne, sH_6.α_eff_ne; rtol = 1e-12)
        @test isapprox(sH_0.Λ_bb_tot, sH_6.Λ_bb_tot; rtol = 1e-12)
        @test isapprox(sH_0.Λ_rec,    sum(sH_6.α_E_sp_g); rtol = 1e-12)
        @test sH_0.Λ_rec > 0.0
    end

    # ==========================================================================
    # Gate 6.2: Balmer (Hα/Hβ/Hγ) & He II 4686/1640 vs data/chianti/caseB_reference.csv
    #           using derived all-Lyman escape probabilities (N_col = 1e25, NO caseB switch!)
    # ==========================================================================
    @testset "6.2 Case-B Line Emissivities (All-Lyman Escape, Zero Switch) & N-Convergence vs SH95" begin
        E_zero = zeros(6)
        N_thick = 1.0e25 # Physically optically thick in ALL Lyman lines (β_{1u} < 1e-8)

        # Verify all Lyman resonance lines (1s -> np, n = 2..16) are flagged is_res with derived sigma0_T1
        res_u_shells = sort(unique(cr_H.shell_n[ln.u] for ln in cr_H.lines if ln.is_res))
        @test res_u_shells == collect(2:16)
        @test all(ln.sigma0_T1 > 0.0 for ln in cr_H.lines if ln.is_res)

        # Smooth physical transition from Case A (N_col = 0) to Case B (N_col = 1e25) as Lyβ, Lyγ trap
        r_sc, inv_n = _rad_factors(cr_H, 1e4, E_zero)
        sH_thin  = solve_atom_qss(cr_H, 1e4, 1e4, 0.0, 1.0, E_zero, r_sc, inv_n; N_col = 0.0)
        sH_mid   = solve_atom_qss(cr_H, 1e4, 1e4, 0.0, 1.0, E_zero, r_sc, inv_n; N_col = 1.0e15)
        sH_thick = solve_atom_qss(cr_H, 1e4, 1e4, 0.0, 1.0, E_zero, r_sc, inv_n; N_col = N_thick)
        Ha_thin  = shell_line_emissivity(cr_H, sH_thin.n_lev,  2, 3; N_col = 0.0,     T = 1e4) / 1e4
        Ha_mid   = shell_line_emissivity(cr_H, sH_mid.n_lev,   2, 3; N_col = 1.0e15,  T = 1e4) / 1e4
        Ha_16    = shell_line_emissivity(cr_H, sH_thick.n_lev, 2, 3; N_col = N_thick, T = 1e4) / 1e4
        Hb_16    = shell_line_emissivity(cr_H, sH_thick.n_lev, 2, 4; N_col = N_thick, T = 1e4) / 1e4
        Hg_16    = shell_line_emissivity(cr_H, sH_thick.n_lev, 2, 5; N_col = N_thick, T = 1e4) / 1e4
        # Trapping Lyβ/Lyγ converts Lyman decays into Balmer emission: Hα(Case A) < Hα(mid) < Hα(Case B)
        @test Ha_thin < Ha_mid < Ha_16
        # SH95 (csv) at T = 1e4 K, ne = 1e4; measured deviations of the default n_lres = 5 atom: Hα -4.4 %, Hβ -1.7 %
        @test isapprox(Ha_16, SH95_REF[("HI", "Halpha", "emis", 1e4, 1e4)]; rtol = 0.07)
        @test isapprox(Hb_16, SH95_REF[("HI", "Hbeta",  "emis", 1e4, 1e4)]; rtol = 0.025)
        # Storey & Hummer (1995) Case B Hγ/Hβ = 0.468 (Osterbrock & Ferland 2006 Table 4.4; Groves et al. 2012, MNRAS 419, 1402 Table 1)
        @test isapprox(Hg_16 / Hb_16, 0.468; rtol = 0.08)

        # N-convergence with Rydberg cascade tail: nmax = 10 -> 16 -> 20 -> 40 already within ~2% of SH95!
        αB_seq = Float64[]
        for nmax in (10, 16, 20, 40)
            cm = build_cr_atom(build_hydrogenic_lres(1; n_lres = 2, nmax = nmax), 6, edges; include_eos_tail = false)
            rs, iv = _rad_factors(cm, 1e4, E_zero)
            push!(αB_seq, solve_atom_qss(cm, 1e4, 1e4, 0.0, 1.0, E_zero, rs, iv; N_col = N_thick).α_B)
        end
        # measured deviation from SH95 αB(1e4 K, 1e4 cm⁻³) is 0.6 % for all four nmax
        @test all(x -> isapprox(x, SH95_REF[("HI", "total", "alphaB", 1e4, 1e4)]; rtol = 0.01), αB_seq)

        # Full l-resolved (n_lres=8, nmax=40) CRAtom vs SH95 Hα, Hβ, He II 4686, He II 1640
        cr_H_hi   = build_cr_atom(build_hydrogenic_lres(1; n_lres = 8, nmax = 40), 6, edges; include_eos_tail = false)
        cr_He2_hi = build_cr_atom(build_hydrogenic_lres(2; n_lres = 8, nmax = 40), 6, edges; include_eos_tail = false)
        rs_hi, iv_hi = _rad_factors(cr_H_hi, 1e4, E_zero)
        sH_hi = solve_atom_qss(cr_H_hi, 1e4, 1e4, 0.0, 1.0, E_zero, rs_hi, iv_hi; N_col = N_thick)
        @test isapprox(shell_line_emissivity(cr_H_hi, sH_hi.n_lev, 2, 3; N_col = N_thick, T = 1e4) / 1e4,
                       SH95_REF[("HI", "Halpha", "emis", 1e4, 1e4)]; rtol = 0.035)
        @test isapprox(shell_line_emissivity(cr_H_hi, sH_hi.n_lev, 2, 4; N_col = N_thick, T = 1e4) / 1e4,
                       SH95_REF[("HI", "Hbeta", "emis", 1e4, 1e4)]; rtol = 0.035)

        rs_he2, iv_he2 = _rad_factors(cr_He2_hi, 1e4, E_zero)
        sHe2_1e10 = solve_atom_qss(cr_He2_hi, 1e4, 1e10, 0.0, 1.0, E_zero, rs_he2, iv_he2; N_col = N_thick)
        @test isapprox(shell_line_emissivity(cr_He2_hi, sHe2_1e10.n_lev, 3, 4; N_col = N_thick, T = 1e4) / 1e10,
                       SH95_REF[("HeII", "4686", "emis", 1e4, 1e10)]; rtol = 0.12)
        @test isapprox(shell_line_emissivity(cr_He2_hi, sHe2_1e10.n_lev, 2, 3; N_col = N_thick, T = 1e4) / 1e10,
                       SH95_REF[("HeII", "1640", "emis", 1e4, 1e10)]; rtol = 0.14)

        # Published Hummer & Storey (1987) / Storey & Hummer (1995) Case B table benchmark
        # loaded directly from data/chianti/caseB_reference.csv (zero caseB switch, N_col = 1e25)
        for (T_cb, ne_cb) in ((1.0e4, 1.0e2), (1.0e4, 1.0e4), (2.0e4, 1.0e2))
            rs_cb, iv_cb = _rad_factors(cr_H, T_cb, E_zero)
            s_thin  = solve_atom_qss(cr_H, T_cb, ne_cb, 0.0, 1.0, E_zero, rs_cb, iv_cb; N_col = 0.0)
            s_thick = solve_atom_qss(cr_H, T_cb, ne_cb, 0.0, 1.0, E_zero, rs_cb, iv_cb; N_col = N_thick)
            Ha_cb = shell_line_emissivity(cr_H, s_thick.n_lev, 2, 3; N_col = N_thick, T = T_cb) / ne_cb
            Hb_cb = shell_line_emissivity(cr_H, s_thick.n_lev, 2, 4; N_col = N_thick, T = T_cb) / ne_cb
            r_Ha  = SH95_REF[("HI", "Halpha", "emis",   T_cb, ne_cb)]
            r_Hb  = SH95_REF[("HI", "Hbeta",  "emis",   T_cb, ne_cb)]
            r_aA  = SH95_REF[("HI", "total",  "alphaA", T_cb, ne_cb)]
            r_aB  = SH95_REF[("HI", "total",  "alphaB", T_cb, ne_cb)]
            @test isapprox(s_thin.α_tot, r_aA; rtol = 0.01)
            @test isapprox(s_thin.α_B,   r_aB; rtol = 0.01)
            # default n_lres = 5 atom, measured: Hα -4.7/-4.4/-1.5 %, Hβ -1.3/-1.7/-0.9 %, Hα/Hβ -3.5/-2.8/-0.6 %
            # (n_lres = 8 still only reaches Hα -2.3 %: the l-collapsed n >= 6 shells and the Seaton tail carry the rest)
            @test isapprox(Hb_cb,        r_Hb; rtol = 0.025)
            @test isapprox(Ha_cb,        r_Ha; rtol = 0.07)
            @test isapprox(Ha_cb / Hb_cb, r_Ha / r_Hb; rtol = 0.052)
        end
        # He II SH95 Case B: α_B (0.4% match) and λ1640 (measured -12.9 % at 1e4 K, -8.7 % at 2e4 K on the runtime cr_He2)
        rs_he2_1, iv_he2_1 = _rad_factors(cr_He2, 1.0e4, E_zero)
        sHe2_1 = solve_atom_qss(cr_He2, 1.0e4, 1.0e2, 0.0, 1.0, E_zero, rs_he2_1, iv_he2_1; N_col = N_thick)
        @test isapprox(sHe2_1.α_B, SH95_REF[("HeII", "total", "alphaB", 1.0e4, 1.0e2)]; rtol = 0.01)
        @test isapprox(shell_line_emissivity(cr_He2, sHe2_1.n_lev, 2, 3; N_col = N_thick, T = 1.0e4) / 1.0e2,
                       SH95_REF[("HeII", "1640", "emis", 1.0e4, 1.0e2)]; rtol = 0.17)
        rs_he2_2, iv_he2_2 = _rad_factors(cr_He2, 2.0e4, E_zero)
        sHe2_2 = solve_atom_qss(cr_He2, 2.0e4, 1.0e2, 0.0, 1.0, E_zero, rs_he2_2, iv_he2_2; N_col = N_thick)
        @test isapprox(shell_line_emissivity(cr_He2, sHe2_2.n_lev, 2, 3; N_col = N_thick, T = 2.0e4) / 1.0e2,
                       SH95_REF[("HeII", "1640", "emis", 2.0e4, 1.0e2)]; rtol = 0.13)
    end

    # ==========================================================================
    # Gate 6.3: Departure Coefficients b_n(n_e) from 10² to 10¹⁸ cm⁻³
    # ==========================================================================
    @testset "6.3 Departure Coefficients b_n(n_e): Case B -> LTE Transition" begin
        T = 1.5e4
        kT = K_BOLTZ * T
        E_zero = zeros(6)
        r_sc, inv_n = _rad_factors(cr_H, T, E_zero)
        lam_e3 = (H_PLANCK^2 / (2.0 * π * M_E * kT))^1.5 * cr_H.mass_lam_ratio

        # Shell n=4 (all l sublevels of the n_lres = 5 atom): departure coefficient of the shell total
        idx4 = findall(==(4), cr_H.shell_n)
        b4_vals = Float64[]
        for ne in (1e2, 1e6, 1e10, 1e14, 1e16, 1e18)
            s = solve_atom_qss(cr_H, T, ne, 0.0, 1.0, E_zero, r_sc, inv_n; N_col = 1.0e25)
            n4_saha = ne * 1.0 * (sum(cr_H.g[idx4]) / (2.0 * cr_H.gplus)) * lam_e3 * exp(cr_H.χ[idx4[1]] / kT)
            push!(b4_vals, sum(s.n_lev[idx4]) / n4_saha)
        end
        # Low density: b_4 < 0.5 (radiative cascade depletes level);
        # intermediate density: collisional-radiative rise (with known SH95 slight >1 overshoot near ne=1e14);
        # high density: b_4 -> 1.000!
        @test 0.05 < b4_vals[1] < 0.5
        @test b4_vals[3] > b4_vals[1] && b4_vals[4] > 0.9
        @test isapprox(b4_vals[end], 1.0; rtol = 1e-2)
    end

    # ==========================================================================
    # Gate 6.4: Exact Level-by-Level LTE Detailed Balance at E_g = B_g(T)
    # ==========================================================================
    @testset "6.4 Exact Level-by-Level LTE Detailed Balance (Ideal & Dense Non-Ideal)" begin
        pt = DEFAULT_PHOTO_MG6
        ot = default_opac_mg6()
        for (ρ, T) in ((1e-12, 3500.0), (1e-10, 1.2e4), (1e-8, 3.5e4), (1e-5, 8.0e4), (1e-3, 1.5e4))
            eq = equilibrate(ρ, T; X = 0.75, Y = 0.25, Z = 0.0)
            nH_tot  = ρ * 0.75 / M_H
            nHe_tot = ρ * 0.25 / M_HE
            xHp = eq.nHp / nH_tot; xH2 = 2.0 * eq.nH2 / nH_tot
            xHep = eq.nHep / nHe_tot; xHepp = eq.nHepp / nHe_tot
            b_g = zeros(6)
            planck_group_fracs!(b_g, T, 6, edges)
            E_eq = A_RAD * T^4 .* b_g

            # Test with nonzero zone thickness dr = 1e14 cm so ALL Lyman escape β_{1u} < 1 are exercised in LTE!
            rhs = primordial_rhs(ρ, T, xHp, xH2, xHep, xHepp, E_eq, b_g, pt; X = 0.75, Y = 0.25, dr = 1.0e14)
            cr_t = rhs.cr_trip
            @test cr_t !== nothing

            # 1. Zero net ionization rate across all 3 atoms (including n > 16 tail Milne inverse!)
            sc_H   = max(1.0, abs(cr_t.H.S_eff * eq.nH), abs(cr_t.H.α_eff_ne * eq.nHp))
            sc_He1 = max(1.0, abs(cr_t.He1.S_eff * eq.nHe), abs(cr_t.He1.α_eff_ne * eq.nHep))
            sc_He2 = max(1.0, abs(cr_t.He2.S_eff * eq.nHep), abs(cr_t.He2.α_eff_ne * eq.nHepp))
            @test abs(cr_t.H.net_ion)   < 1e-11 * sc_H
            @test abs(cr_t.He1.net_ion) < 1e-11 * sc_He1
            @test abs(cr_t.He2.net_ion) < 1e-11 * sc_He2

            # 2. Exact zero net bound–bound + 2-photon cooling in every group (relative to gross line emission)!
            gross_H   = max(1.0, sum(cr_t.H.n_lev[ln.u]   * ln.Aul * ln.ΔE for ln in cr_H.lines))
            gross_He1 = max(1.0, sum(cr_t.He1.n_lev[ln.u] * ln.Aul * ln.ΔE for ln in cr_He1.lines))
            gross_He2 = max(1.0, sum(cr_t.He2.n_lev[ln.u] * ln.Aul * ln.ΔE for ln in cr_He2.lines))
            for g in 1:6
                @test abs(cr_t.H.Λ_bb_g[g])   < 1e-10 * gross_H
                @test abs(cr_t.He1.Λ_bb_g[g]) < 1e-10 * gross_He1
                @test abs(cr_t.He2.Λ_bb_g[g]) < 1e-10 * gross_He2
            end

            # 3. Exact level-by-level Boltzmann + Potekhin ratio n_u / n_l!
            nc = eq.ne + eq.nH + eq.nH2 + eq.nHe + eq.nHep
            for (cm, res) in ((cr_H, cr_t.H), (cr_He1, cr_t.He1), (cr_He2, cr_t.He2))
                res.n_lev[1] > 1e-100 || continue
                for i in 2:min(6, cm.N)
                    expected = (cm.g[i] / cm.g[1]) * exp(-(cm.E[i] - cm.E[1]) / (K_BOLTZ * T) -
                                                         nc * (cm.v_ub[i] - cm.v_ub[1]))
                    expected > 1e-80 || continue
                    @test isapprox(res.n_lev[i] / res.n_lev[1], expected; rtol = 1e-10)
                end
            end

            # 4. Exact MultigroupOpacity Kirchhoff-Milne balance using CR populations!
            χR = zeros(6); κP = zeros(6); κE = zeros(6); em = zeros(6)
            eval_multigroup_opacity!(χR, κP, κE, em, ρ, T, E_eq, b_g,
                                     eq.nH, eq.nHp, eq.nH2, eq.nHe, eq.nHep, eq.nHepp,
                                     eq.ne, rhs.nHm, ot;
                                     X = 0.75, Y = 0.25, lnK_Hm1 = rhs.lnK_Hm1, cr_trip = cr_t)
            for g in 1:6
                @test isapprox(κE[g], κP[g]; rtol = 1e-12)
                if E_eq[g] > 1e-150
                    @test isapprox(C_LIGHT * κE[g] * E_eq[g], em[g]; rtol = 1e-9)
                end
            end
        end
    end

    # ==========================================================================
    # Gate 6.6: Coronal Ionization Equilibrium over 10⁴–10⁶ K (ne = 1, ng = 6 & ng = 0)
    # ==========================================================================
    @testset "6.6 Coronal Ionization Equilibrium (10⁴–10⁶ K) & Zero-Group (ng == 0) RHD nkcheck" begin
        E_zero = zeros(6)
        ne = 1.0
        cr_H0, cr_He1_0, cr_He2_0 = get_cr_atoms(0, Float64[])
        function _coronal_fracs(T::Float64)
            r_sc, inv_n = _rad_factors(cr_H, T, E_zero)
            sH   = solve_atom_qss(cr_H,   T, ne, 1.0, 1.0, E_zero, r_sc, inv_n)
            sHe1 = solve_atom_qss(cr_He1, T, ne, 1.0, 1.0, E_zero, r_sc, inv_n)
            sHe2 = solve_atom_qss(cr_He2, T, ne, 1.0, 1.0, E_zero, r_sc, inv_n)
            rH = sH.S_eff / sH.α_eff_ne
            xHp = rH / (1.0 + rH)
            r1 = sHe1.S_eff / sHe1.α_eff_ne
            r2 = sHe2.S_eff / sHe2.α_eff_ne
            den = 1.0 + r1 + r1 * r2
            return (xH = 1.0 / (1.0 + rH), xHp = xHp,
                    xHe0 = 1.0 / den, xHep = r1 / den, xHepp = r1 * r2 / den)
        end
        c1 = _coronal_fracs(1.0e4)
        c2 = _coronal_fracs(2.0e4)
        c5 = _coronal_fracs(5.0e4)
        c15 = _coronal_fracs(1.5e5)
        c100 = _coronal_fracs(1.0e6)
        @test c1.xHp < 0.05                    # H mostly neutral at 1e4 K
        @test c2.xHp > 0.80                    # H transitions to ionized near 1.5–2e4 K
        @test c2.xHe0 > 0.80                   # He still mostly neutral at 2e4 K
        @test c5.xHep > 0.70                   # He⁺ dominates near 5e4 K
        @test c15.xHepp > 0.80                 # He²⁺ dominates by 1.5e5 K
        @test c100.xHp > 0.9999 && c100.xHepp > 0.999
        # Exact consistency between ng = 0 and ng = 6 (E_g = 0) at T = 2e4 K
        sH0_2 = solve_atom_qss(cr_H0, 2.0e4, ne, 1.0, 1.0, Float64[], Float64[], Float64[])
        rH0 = sH0_2.S_eff / sH0_2.α_eff_ne
        @test isapprox(c2.xHp, rH0 / (1.0 + rH0); rtol = 1e-12)

        # Zero-group (radiation.enabled = false) coupled primordial hydro+kinetics passes nkcheck!
        cfg_ng0 = TitanConfig(
            mesh = MeshConfig(geometry = :planar, mode = :lagrangian),
            hydro = HydroConfig(gravity = :none),
            radiation = RadiationConfig(enabled = false, ngroups = 0),
            convection = ConvectionConfig(enabled = false),
            microphysics = MicrophysicsConfig(eos = :free_energy, opacity = :multigroup_primordial,
                                              kinetics = :primordial_coupled, include_deuterium = false,
                                              include_nucnet = false, include_neutrinos = false),
        )
        st0 = SimState(8, cfg_ng0)
        for j in 1:9
            st0.r[j] = (j - 1) * 1.0e14
        end
        st0.rho .= 1.0e-18
        st0.T   .= [1.0e4 + 500.0 * k for k in 1:8]
        st0.u   .= 1.0e4
        st0.x_chem[I_HP, :]   .= 0.3
        st0.x_chem[I_H2, :]   .= 1.0e-5
        st0.x_chem[I_HEP, :]  .= 0.05
        st0.x_chem[I_HEPP, :] .= 1.0e-4
        bc0  = BoundarySpec(inner_kind = :wall, outer_kind = :wall)
        old0 = build_old_stage(st0, cfg_ng0)
        res_chk0 = nkcheck(st0, old0, cfg_ng0, bc0, 1.0e5, 1.0)
        @test res_chk0.max_rel_err < 1.0e-6
        @test res_chk0.plateau_ok
    end

    # ==========================================================================
    # Gate 6.7: (e, P) Continuity with FreeEnergyEOS LTE EOS (incl. H₂)
    # ==========================================================================
    @testset "6.7 (e, P) Continuity with FreeEnergyEOS LTE EOS (incl. H₂)" begin
        cfg_nl = TitanConfig(
            radiation = RadiationConfig(enabled = true, ngroups = 6, edges_ev = copy(edges)),
            microphysics = MicrophysicsConfig(eos = :free_energy, opacity = :multigroup_primordial,
                                              kinetics = :primordial_coupled, include_deuterium = false),
        )
        for (ρ, T) in ((1e-14, 1200.0), (1e-12, 3500.0), (1e-10, 1.2e4), (1e-8, 3.5e4), (1e-5, 8.0e4), (1e-3, 1.5e4))
            eq = equilibrate(ρ, T; X = 0.75, Y = 0.25, Z = 0.0)
            nH_tot = ρ * 0.75 / M_H; nHe_tot = ρ * 0.25 / M_HE
            x = [eq.nHp / nH_tot, 2.0 * eq.nH2 / nH_tot, eq.nHep / nHe_tot, eq.nHepp / nHe_tot]
            b_g = zeros(6); planck_group_fracs!(b_g, T, 6, edges)
            E_eq = A_RAD * T^4 .* b_g
            p_cr, u_cr, _ = eval_eos(ρ, T, cfg_nl; x_chem = x, E_g = E_eq, dr = 1e12)
            lte = eos_lte(ρ, T; X = 0.75, Y = 0.25, Z = 0.0)
            @test isapprox(p_cr, lte.P; rtol = 1e-11)
            @test isapprox(u_cr, lte.e; rtol = 1e-11)
        end
        # Coronal non-LTE excitation energy is physically ~2e-10 * CHI_H_ERG (vs ~0.98 in Boltzmann!) at T=1e5 K, ne=1
        r_sc, inv_n = _rad_factors(cr_H, 1e5, zeros(6))
        s_cor = solve_atom_qss(cr_H, 1e5, 1.0, 1.0, 1.0, zeros(6), r_sc, inv_n)
        @test s_cor.E_exc < 1e-9 * CHI_H_ERG
    end

    # ==========================================================================
    # Gate 6.8: Exact IFT AD vs FD on solve_atom_qss AND Gate 1 nkcheck on Full 24-eq Residual
    # ==========================================================================
    @testset "6.8 Exact IFT ForwardDiff & Full 24-Equation Gate 1 nkcheck" begin
        # 1. Direct AD vs central FD V-min on solve_atom_qss w.r.t. (T, ne, E_4)
        T0 = 1.8e4; ne0 = 1e8; nH0 = 1e6; nHp0 = 1e8
        b0 = zeros(6); planck_group_fracs!(b0, 3.0e4, 6, edges)
        E0 = 1e-4 * A_RAD * (3.0e4)^4 .* b0
        f_qss(v) = begin
            T_, ne_, E4_ = v[1], v[2], v[3]
            Eg_ = [g == 4 ? E4_ : convert(typeof(E4_), E0[g]) for g in 1:6]
            cr_t = solve_cr_triplet(T_, ne_, nH0, nHp0, 1e5, 1e7, 1e5, Eg_, 6, edges)
            return [cr_t.H.net_ion, cr_t.H.Λ_bb_g[2], cr_t.H.α_bf_net_g[4], cr_t.H.E_exc,
                    cr_t.He1.net_ion, cr_t.He2.net_ion]
        end
        v0 = [T0, ne0, E0[4]]
        J_ad = ForwardDiff.jacobian(f_qss, v0)
        best_err = fill(Inf, 6, 3)
        for hfac in (1e-3, 1e-4, 1e-5, 1e-6)
            for j in 1:3
                h = hfac * v0[j]
                vp = copy(v0); vp[j] += h
                vm = copy(v0); vm[j] -= h
                col = (f_qss(vp) .- f_qss(vm)) ./ (2.0 * h)
                for i in 1:6
                    denom = max(abs(J_ad[i, j]), abs(col[i]), 1e-30)
                    err = abs(J_ad[i, j] - col[i]) / denom
                    err < best_err[i, j] && (best_err[i, j] = err)
                end
            end
        end
        for i in 1:6, j in 1:3
            @test best_err[i, j] < 1e-6
        end

        # 2. Full 24-unknown/zone RHD + MG6 + CR H/He + D/HD + TDC Gate 1 nkcheck
        cfg_full = TitanConfig(
            mesh = MeshConfig(geometry = :spherical, mode = :eulerian, regular_centre = true),
            hydro = HydroConfig(gravity = :newtonian),
            radiation = RadiationConfig(enabled = true, ngroups = 6, edges_ev = copy(edges), t_cmb = 54.5),
            microphysics = MicrophysicsConfig(eos = :free_energy, opacity = :multigroup_primordial,
                                              kinetics = :primordial_coupled, include_deuterium = true,
                                              include_h2_ali = false, include_nucnet = false, include_neutrinos = false),
            convection = ConvectionConfig(enabled = true, alpha_mlt = 1.5),
            solver = SolverConfig(integrator = :be, dt_init = 1e3, newton_tol = 1e-6, use_krylov = true),
        )
        nz = 8
        st = SimState(nz, cfg_full)
        st.r .= collect(range(0.0, 4.0e14; length = nz + 1))
        for k in 1:nz
            frac = (k - 0.5) / nz
            st.rho[k] = 1e-10 * exp(-1.5 * frac)
            st.T[k]   = 1.2e4 * exp(-0.6 * frac)
            bk = zeros(6); planck_group_fracs!(bk, st.T[k], 6, edges)
            for g in 1:6; st.E[g, k] = max(0.7 * A_RAD * st.T[k]^4 * bk[g], 1e-30); end
        end
        st.m[1] = 0.0
        for k in 1:nz; st.m[k + 1] = st.m[k] + st.rho[k] * (4.0 * π / 3.0) * (st.r[k + 1]^3 - st.r[k]^3); end
        for j in 2:nz; st.u[j] = -1e5 * (j / nz); st.w[j] = 5e3; end
        st.x_chem[I_HP, :] .= 0.25; st.x_chem[I_H2, :] .= 0.05
        st.x_chem[I_HEP, :] .= 0.05; st.x_chem[I_HEPP, :] .= 1e-4
        st.x_chem[I_DP, :] .= 0.20; st.x_chem[I_HD, :] .= 0.05
        bc = BoundarySpec(inner_kind = :wall, outer_kind = :wall, rad_inner = :reflect, rad_outer = :cmb, T_rad_outer = 54.5)
        old = build_old_stage(st, cfg_full)
        chk = nkcheck(st, old, cfg_full, bc, 1e5, 1.0)
        @test chk.max_rel_err < 1e-6
    end

    # ==========================================================================
    # Gate 6.5: 100-Zone Static Strömgren Sphere & Iliev et al. (2006) Tests 1 & 2
    # ==========================================================================
    @testset "6.5 100-Zone Iliev06 Tests 1 & 2 (Strömgren Sphere & Photoheated H II)" begin
        # Iliev et al. (2006, MNRAS 371, 1057) Test 1 & Test 2 setup:
        # Pure H (X=1.0, Y=0.0), n_H = 1e-3 cm⁻³, N_γ = 5e48 s⁻¹ from T_* = 10⁵ K BB.
        # Analytic Strömgren radius R_S = (3 N_γ / (4π n_H² α_B))^(1/3) ≈ 5.4 kpc at T = 10⁴ K.
        KPC = 3.085677581491367e21
        nz = 100
        nH0 = 1.0e-3
        ρ0  = nH0 * M_H
        R_in  = 0.2 * KPC
        R_out = 8.0 * KPC
        N_gam_target = 5.0e48

        T_star = 1.0e5
        b_st = zeros(6); planck_group_fracs!(b_st, T_star, 6, edges)
        pt = DEFAULT_PHOTO_MG6
        # Compute exact ionizing photon yield per unit bolometric luminosity [photons erg⁻¹] for 10⁵ K BB
        η_gam = 0.0
        for g in 4:6
            i1 = pt.g_start[g]; i2 = pt.g_start[g + 1] - 1
            ν_ref = pt.ν_nodes[i1]
            num_E = 0.0; num_N = 0.0
            for q in i1:i2
                ν = pt.ν_nodes[q]; dw = pt.w_dν[q]
                hν = H_PLANCK * ν
                x = hν / (K_BOLTZ * T_star)
                dx = (hν - H_PLANCK * ν_ref) / (K_BOLTZ * T_star)
                w = (2.0 * H_PLANCK * ν^3 / C_LIGHT^2) * exp(-dx) / (-expm1(-x)) * dw
                num_E += w
                num_N += w / hν
            end
            η_gam += b_st[g] * (num_N / num_E)
        end
        L_iliev = N_gam_target / η_gam
        R_S_1e4 = cbrt(3.0 * N_gam_target / (4.0 * π * nH0^2 * 2.59e-13))
        @test isapprox(R_S_1e4 / KPC, 5.4; rtol = 0.03)

        # --- Full 100-Zone Lagrangian Multigroup CR Photoionized + Photoheated H II Region (Iliev06 Test 5 at t = 10 Myr) ---
        MYR = 3.15576e13
        T_bg = 0.1 # Iliev06 Test 5 has negligible background radiation (no 2.725 K CMB IR drain)
        cfg_il5 = TitanConfig(
            mesh = MeshConfig(geometry = :spherical, mode = :lagrangian, regular_centre = false),
            hydro = HydroConfig(gravity = :none),
            radiation = RadiationConfig(enabled = true, ngroups = 6, edges_ev = copy(edges), t_cmb = T_bg),
            microphysics = MicrophysicsConfig(eos = :free_energy, opacity = :multigroup_primordial,
                                              kinetics = :primordial_coupled,
                                              x_primordial = 1.0, y_primordial = 0.0,
                                              include_deuterium = false, include_h2_ali = false,
                                              include_nucnet = false, include_neutrinos = false),
            convection = ConvectionConfig(enabled = false),
            solver = SolverConfig(integrator = :be, theta_be = 1.0,
                                  dt_init = 0.2 * MYR, dt_min = 1.0e5, dt_max = 1.0 * MYR,
                                  newton_tol = 1e-4, use_krylov = true),
        )
        st = SimState(nz, cfg_il5)
        st.r .= collect(range(R_in, R_out; length = nz + 1))
        st.rho .= ρ0
        st.T   .= 100.0
        st.m[1] = 0.0
        b_bg = zeros(6); planck_group_fracs!(b_bg, T_bg, 6, edges)
        for k in 1:nz
            st.m[k + 1] = st.m[k] + ρ0 * (4.0 * π / 3.0) * (st.r[k + 1]^3 - st.r[k]^3)
            for g in 1:6
                st.E[g, k] = max(A_RAD * T_bg^4 * b_bg[g], 1e-30)
            end
        end
        st.x_chem[I_HP, :] .= 1.2e-3
        st.x_chem[I_H2, :] .= 1e-10
        st.x_chem[I_HEP, :] .= 1e-6
        st.x_chem[I_HEPP, :] .= 1e-10

        bc_il = BoundarySpec(inner_kind = :wall, outer_kind = :wall,
                             rad_inner = :flux, T_rad_inner = T_star, L_rad_inner = L_iliev,
                             rad_outer = :cmb, T_rad_outer = T_bg)
        L_il  = EqLayout(cfg_il5)
        nk_il = NKWorkspace(L_il.neqn, nz + 1; max_gmres = 40)

        # Advance 100-zone Lagrangian 6-group RHD + CR atom to published Iliev et al. (2006/2009)
        # Test 5 epoch t = 10.0 Myr (first published output in the 10-500 Myr Test 5 series!)
        t_target = 10.0 * MYR
        n_ok = 0
        for _ in 1:30
            res = advance_step!(st, nk_il, cfg_il5, bc_il, L_il; dt_cap = t_target - st.time)
            res.ok || break
            n_ok += 1
            st.time >= t_target - 1.0 && break
            if res.niters <= 8
                st.dt_next = min(max(st.dt_next, 1.3 * res.dt_used), cfg_il5.solver.dt_max)
            end
        end
        @test n_ok >= 10
        @test isapprox(st.time / MYR, 10.0; atol = 1e-3) # exact published 10 Myr Iliev06 Test 5 epoch
        # Find ionization front radius r_I where x_Hp crosses 0.5
        r_mid = [0.5 * (st.r[k] + st.r[k + 1]) for k in 1:nz]
        k_if = findlast(k -> st.x_chem[I_HP, k] > 0.5, 1:nz)
        @test k_if !== nothing && k_if >= 18 && k_if < nz - 10
        r_I = r_mid[k_if]
        # Published Iliev et al. (2006, MNRAS 371, 1057; 2009, MNRAS 400, 1283) Test 5 code band at 10 Myr: 2.3-3.2 kpc
        @test 2.3 <= r_I / KPC <= 3.2
        # Inside H II region: highly ionized (x_Hp > 0.99) and photoheated to T ~ 1.0e4-2.5e4 K
        @test st.x_chem[I_HP, 5] > 0.99
        @test 0.9e4 < st.T[5] < 2.5e4
        # Outside I-front: remains cold neutral gas
        @test st.x_chem[I_HP, nz] < 0.05
        @test st.T[nz] < 500.0
        # Pressure-driven outward gas expansion initiated inside the H II region (u_max ~ 0.9 km/s at 10 Myr)
        @test maximum(st.u) > 5.0e4
        # Compare r_I(10 Myr) against analytic Strömgren evolution R_S(T_HII) * (1 - exp(-t/t_rec(T_HII)))^(1/3)
        T_hii = st.T[max(1, k_if ÷ 2)]
        nH_hii = st.rho[max(1, k_if ÷ 2)] / M_H
        r_sc_h, inv_n_h = _rad_factors(cr_H, T_hii, zeros(6))
        α_eff_hii = solve_atom_qss(cr_H, T_hii, nH_hii, 0.0, 1.0, zeros(6), r_sc_h, inv_n_h; N_col = 0.0).α_B
        t_rec_hii = 1.0 / (nH_hii * α_eff_hii)
        R_S_pred = cbrt(3.0 * N_gam_target / (4.0 * π * nH_hii^2 * α_eff_hii))
        r_I_pred = R_S_pred * cbrt(1.0 - exp(-st.time / t_rec_hii))
        @info "Gate 6.5 Iliev06 Test 5 (100-zone, t=10 Myr)" n_ok t_Myr=(st.time / MYR) k_if r_I_kpc=(r_I / KPC) r_I_pred_kpc=(r_I_pred / KPC) T_hii umax_kms=(maximum(st.u) / 1e5) xHp_in=st.x_chem[I_HP, 5] xHp_out=st.x_chem[I_HP, nz]
        @test 0.85 < r_I / r_I_pred < 1.25
    end

    # ==========================================================================
    # 6.9 Derived Irons (1979) Voigt Single-Flight Escape & Cumulative Outward Lyman Columns
    # ==========================================================================
    @testset "6.9 Voigt Single-Flight Escape (Irons 1979) & Cumulative Outward Lyman Columns" begin
        # 1. Bicubic spline voigt_escape_prob vs exact composite Gauss-Legendre voigt_escape_exact
        max_rel_v = 0.0
        for a in (1e-8, 1e-6, 4.7e-4, 1e-2, 0.2),
            τ0 in (0.0, 1e-4, 0.1, 1.0, 10.0, 1e3, 1e5, 1e8, 1e12)
            ex = voigt_escape_exact(τ0, a)
            sp = voigt_escape_prob(τ0, a)
            rel = abs(sp - ex) / max(ex, 1e-30)
            max_rel_v = max(max_rel_v, rel)
        end
        @test max_rel_v < 5e-4
        # Exact Lorentz-wing asymptote β_V(τ0, a) -> (2 / π^(1/4)) √(a / τ0) for a τ0 >= 1e5
        for (τ0, a) in ((1e9, 4.7e-4), (1e12, 1e-5), (1e7, 0.1))
            asym = (2.0 / π^0.25) * sqrt(a / τ0)
            @test isapprox(voigt_escape_prob(τ0, a), asym; rtol = 2e-4)
        end
        # ForwardDiff AD vs central FD in BOTH τ0 and a (including across a*τ0 transition [1e4, 1e5])
        for (τ0, a) in ((0.5, 4.7e-4), (1e4, 4.7e-4), (5e7, 4.7e-4), (1e8, 4.7e-4), (1e9, 4.7e-4))
            g_ad = ForwardDiff.gradient(v -> voigt_escape_prob(v[1], v[2]), [τ0, a])
            hτ = 1e-6 * τ0; ha = 1e-6 * a
            g_fd = [(voigt_escape_prob(τ0 + hτ, a) - voigt_escape_prob(τ0 - hτ, a)) / (2hτ),
                    (voigt_escape_prob(τ0, a + ha) - voigt_escape_prob(τ0, a - ha)) / (2ha)]
            @test all(isfinite, g_ad)
            @test g_ad[1] < 0.0 && g_ad[2] > 0.0   # monotone: larger τ0 traps more, larger a escapes more via wings
            @test norm(g_ad .- g_fd) / max(norm(g_fd), 1e-30) < 1e-5
        end

        # 2. Per-line natural damping parameter av_T1 populated on all resonance lines of H I, He I, He II
        cr_H, cr_He1, cr_He2 = get_cr_atoms(6, collect(DEFAULT_MG6_EDGES_EV))
        for cr in (cr_H, cr_He1, cr_He2)
            @test all(ln.av_T1 > 0.0 for ln in cr.lines if ln.is_res)
            @test all(ln.av_T1 == 0.0 for ln in cr.lines if !ln.is_res)
        end
        # Check H I Lyα natural damping a_v(1e4 K) matches textbook 4.716e-4
        lya_ln = first(ln for ln in cr_H.lines if ln.is_res && cr_H.shell_n[ln.u] == 2)
        @test isapprox(lya_ln.av_T1 / sqrt(1.0e4), 4.716e-4; rtol = 2e-3)

        # 3. Multi-zone cumulative outward Lyman column trapping + exact nkcheck J·v < 1e-6
        edges6 = collect(DEFAULT_MG6_EDGES_EV)
        cfg_mc = TitanConfig(
            mesh = MeshConfig(geometry = :spherical, mode = :lagrangian, regular_centre = true),
            hydro = HydroConfig(gravity = :none),
            radiation = RadiationConfig(enabled = true, ngroups = 6, edges_ev = edges6, t_cmb = 2.73),
            microphysics = MicrophysicsConfig(eos = :free_energy, opacity = :multigroup_primordial,
                                              kinetics = :primordial_coupled,
                                              include_deuterium = false, include_h2_ali = false,
                                              include_nucnet = false, include_neutrinos = false),
            convection = ConvectionConfig(enabled = false),
            solver = SolverConfig(integrator = :be, dt_init = 1e6, dt_min = 1e-2, dt_max = 1e9,
                                  newton_tol = 1e-7, use_krylov = true),
        )
        nz_mc = 8
        st_mc = SimState(nz_mc, cfg_mc)
        st_mc.r .= collect(range(0.0, 8.0e14; length = nz_mc + 1))
        for k in 1:nz_mc
            st_mc.rho[k] = k <= 2 ? 1.0e-22 : 1.0e-18   # optically thin inner zone surrounded by thick outer neutral envelope!
            st_mc.T[k]   = 1.2e4 + 50.0 * k
            st_mc.u[k]   = 1.0e3 * (k - 1)
            st_mc.x_chem[I_HP, k]   = k <= 2 ? 0.5 : 1.0e-3
            st_mc.x_chem[I_H2, k]   = 1.0e-10
            st_mc.x_chem[I_HEP, k]  = 1.0e-3
            st_mc.x_chem[I_HEPP, k] = 1.0e-6
            b_k = zeros(6); planck_group_fracs!(b_k, 8000.0, 6, edges6)
            for g in 1:6
                st_mc.E[g, k] = 1.0e-12 * A_RAD * 8000.0^4 * max(b_k[g], 1e-6)
            end
        end
        st_mc.m[1] = 0.0
        for k in 1:nz_mc
            st_mc.m[k + 1] = st_mc.m[k] + st_mc.rho[k] * (4.0 * π / 3.0) * (st_mc.r[k + 1]^3 - st_mc.r[k]^3)
        end
        NcH, NcHe1, NcHe2 = state_lyman_cols(st_mc, cfg_mc)
        # Inner zone sees overlying neutral envelope column >> its own local column!
        dr1 = st_mc.r[2] - st_mc.r[1]
        sp1 = species_densities(st_mc.rho[1], 0.75, 0.25, st_mc.x_chem[I_HP, 1], st_mc.x_chem[I_H2, 1],
                                st_mc.x_chem[I_HEP, 1], st_mc.x_chem[I_HEPP, 1])
        @test NcH[1] > 1.0e3 * (sp1.nH * dr1)
        @test NcH[1] > NcH[nz_mc]
        # Verify residual! responds to overlying envelope (cumulative column traps zone-1 Group-3 Lyman emission!)
        bc_mc = BoundarySpec(inner_kind = :wall, outer_kind = :wall,
                             rad_inner = :reflect, rad_outer = :cmb, T_rad_outer = 2.73)
        L_mc = EqLayout(cfg_mc)
        old_mc = build_old_stage(st_mc, cfg_mc)
        sc_mc  = compute_scales(st_mc, cfg_mc)
        R_cum  = zeros(L_mc.neqn * (nz_mc + 1))
        residual!(R_cum, zeros(L_mc.neqn * (nz_mc + 1)), st_mc, old_mc, sc_mc, cfg_mc, bc_mc, L_mc, 1e6, 1.0)
        st_thin = deepcopy(st_mc)
        st_thin.rho[3:end] .= 1.0e-26
        old_thin = build_old_stage(st_thin, cfg_mc)
        sc_thin  = compute_scales(st_thin, cfg_mc)
        R_thin = zeros(L_mc.neqn * (nz_mc + 1))
        residual!(R_thin, zeros(L_mc.neqn * (nz_mc + 1)), st_thin, old_thin, sc_thin, cfg_mc, bc_mc, L_mc, 1e6, 1.0)
        # Inner zone (k = 1) Group-3 (Lyman-band) emission is trapped by >90% due to overlying neutral envelope!
        iE_ly = idx_E(L_mc, 3)
        @test abs(R_cum[iE_ly]) < 0.1 * abs(R_thin[iE_ly])
        # Exact J·v directional-derivative consistency check (full non-local cumulative Lyman columns!)
        chk = nkcheck(st_mc, old_mc, cfg_mc, bc_mc, 1e6, 1.0)
        @test chk.max_rel_err < 1e-6
    end
end

@testset "Atomic rate solves reuse pivot storage across successes and failures" begin
    A = [0.0 2.0; 3.0 4.0]
    B = [2.0 -1.0; 5.0 3.0]
    @test_throws DimensionMismatch ModelAtom._atom_lu!(copy(A),zeros(LinearAlgebra.BlasInt,1))
    for S in (Float64,ForwardDiff.Dual{Nothing,Float64,2})
        ws = ModelAtom._AtomWS{S}(3,1)
        other = ModelAtom._AtomWS{S}(3,1)
        @test ws.pivots !== other.pivots
        if applicable(LAPACK.getrf!, A, ws.pivots)
            @test ModelAtom._atom_lu!(copy(A),ws.pivots).ipiv === ws.pivots
        end
        lift = x -> S===Float64 ? x : S(x,ForwardDiff.Partials((1.0,-x)))
        rhs = lift.(B)
        for M in (A,[1.0 2.0; 2.0 4.0],[NaN 0.0; 0.0 1.0],[3.0 1.0; 1.0 2.0],A)
            mat = lift.(M)
            expected = ModelAtom._solve_mmat_ift(mat,rhs)
            result = ModelAtom._solve_mmat_ift_ws(ws,copy(mat),rhs)
            @test isequal(result,expected)
            if all(isfinite,expected)
                @test isequal(copy(result), ModelAtom._solve_mmat_ift_ws(other,copy(mat),rhs))
            else
                @test all(isnan,result)
            end
        end
    end
end

# Failure convention (Unification rule 6): an invalid or non-finite atom input never throws.  The solve returns NaN in
# every value and every partial (non-finite residual -> line search / step rejection).  Regression: a Newton trial state with
# T = 0.24 K made the top-shell photoionization rate 0 * Inf = NaN and `lu!` threw an untyped ArgumentError out of the step.
@testset "ModelAtom: invalid inputs surface as NaN, never as an untyped exception" begin
    edges = collect(DEFAULT_MG6_EDGES_EV)
    bad = (NaN, -1.0, 0.0, Inf, -Inf)
    base = (T = 1.0e4, ne = 1.0e6, nH = 1.0e6, nHp = 1.0e6, nHe = 1.0e5, nHep = 1.0e4, nHepp = 1.0e3)
    mkd(v, k) = ForwardDiff.Dual{Nothing,Float64,3}(v, ForwardDiff.Partials{3,Float64}(ntuple(c -> 0.01 * v * (c + k), 3)))
    function call(vals, ng, dual)
        mk = dual ? (v, k) -> mkd(v, k) : (v, k) -> v
        Tv = vals.T
        Eg = ng == 0 ? Float64[] : [1.0e-3 * A_RAD * 1.0e4^4 * f for f in (0.30, 0.10, 0.05, 0.02, 0.01, 0.004)]
        return solve_cr_triplet(mk(vals.T, 1), mk(vals.ne, 2), mk(vals.nH, 3), mk(vals.nHp, 4), mk(vals.nHe, 5),
                                mk(vals.nHep, 6), mk(vals.nHepp, 7), Eg, ng, ng == 0 ? Float64[] : edges;
                                dr = mk(1.0e9, 8), nc = mk(1.0e8, 9))
    end
    for ng in (0, 6), dual in (false, true), name in keys(base), b in bad
        vals = merge(base, NamedTuple{(name,)}((b,)))
        r = try
            call(vals, ng, dual)
        catch e
            e
        end
        @test !(r isa Exception)
        if !(r isa Exception) && name === :T
            # T not finite or not positive: every output is NaN, in value and in all partials
            for at in (r.H, r.He1, r.He2)
                @test isnan(ForwardDiff.value(at.net_ion)) && isnan(ForwardDiff.value(at.Λ_bb_tot))
                @test all(x -> isnan(ForwardDiff.value(x)), at.n_lev)
                dual && @test all(isnan, ForwardDiff.partials(at.net_ion).values)
            end
        end
    end
    # Cold positive trial temperatures remain distinct from invalid inputs.
    for dual in (false, true), T in (0.24, 1.0, 2.0)
        r = try
            call(merge(base, (T = T,)), 6, dual)
        catch e
            e
        end
        @test !(r isa Exception)
    end
    # Exact H I trial of the failing 4-zone ABN02 step. The old tail
    # inverse overflowed before multiplication by the top Boltzmann
    # factor. This tests arithmetic only, outside the reference fit.
    crH = get_cr_atoms(6, edges)[1]
    Eg = [6.674847191350255e-8, 5.784023843281894e-20, 3.049828018419035e-25, 8.997183153732468e-24, 3.0218832041144237e-30, 1.8814913072678833e-32]
    rg = [2.6059224879340496e9, 3.058788640526139e-16, 4.94296499736611e-25, 8.162459817981248e-24, 4.62922210547379e-31, 2.6585711477062597e-34]
    ig = [3.90409310240239e16, 5288.340303228352, 1.6207356505067576, 0.9072239253676928, 0.15318997435674897, 0.014130127189196401]
    rtrial = try
        solve_atom_qss(crH, 0.24121660587229649, 0.0004181067212774307, 3.958551565681229, 0.0004180983977638849, Eg, rg, ig;
                       N_col = 2.552832013538459e20, nc = 4.292335946258848, dmu_nonub = 5.9055525240906564e-5)
    catch e
        e
    end
    @test !(rtrial isa Exception)
    if !(rtrial isa Exception)
        @test all(k -> all(isfinite, getfield(rtrial,k)), fieldnames(typeof(rtrial)))
        @test all(>=(0),rtrial.n_lev) && rtrial.n_tail >= 0
        # One rounding allowance per term in the population sum.
        @test isapprox(sum(rtrial.n_lev)+rtrial.n_tail,3.958551565681229;
                       rtol=(crH.N+1)*eps())
    end
    # a valid state is untouched (finite)
    r = call(base, 6, true)
    @test isfinite(ForwardDiff.value(r.H.net_ion)) && all(isfinite, ForwardDiff.partials(r.H.net_ion).values)
    # the direct linear-solve entry points: non-finite / singular -> NaN, never an exception
    Af = [1.0 NaN; 0.0 1.0]; Bf = [1.0 2.0; 3.0 4.0]
    @test all(isnan, ModelAtom._solve_mmat_ift(Af, Bf))
    @test all(isnan, ModelAtom._solve_mmat_ift([1.0 2.0; 2.0 4.0], Bf))
    D = ForwardDiff.Dual{Nothing,Float64,2}
    P2(a, b) = ForwardDiff.Partials{2,Float64}((a, b))
    Ad = D[D(1.0, P2(1.0, 0.0)) D(Inf, P2(0.0, 0.0)); D(0.0, P2(0.0, 0.0)) D(1.0, P2(0.0, 1.0))]
    Bd = fill(D(1.0, P2(0.0, 0.0)), 2, 2)
    Ud = ModelAtom._solve_mmat_ift(Ad, Bd)
    @test all(u -> isnan(ForwardDiff.value(u)) && all(isnan, ForwardDiff.partials(u).values), Ud)
end
