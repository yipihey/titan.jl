# VEF source function + electron conduction gates (v2-prod-vef)
#   T1  isothermal LTE bath: the two-level VEF source S = (1-w) S_th + w J equals B_g (f = 1/3, h = 0, g_out = 1/2, 0 <= w <= 1)
#   T2  LTE diffusion limit: photon flux (conduction-free chi_R) + conductive gas-energy flux = the old folded
#       -(4acT^3/3rho)(1/kappa_R,rad + 1/kappa_cond) grad T
#   T3  electron-degeneracy corrections use the free-electron density; full ionization recovers the published values
#   T1b inverted (net kappa_P < 0) group: S_th = (eta/4pi + kappa_st J)/kappa_abs finite, positive, continuous through kappa_P = 0
#   T4  FD-vs-AD J.v on a stellar-regime polytrope (conduction non-negligible), same tolerances as test_production_gates D1
#   T5  conduction-only planar slab through `residual!`: T-row divergence vs the exact discrete / analytic divergence
#   T6  FD-vs-AD J.v on a state with K_cond/K_rad >= 0.1
# Standalone: `julia --project=. test/test_vef_lte.jl`.  TITAN_VEF_ONLY=T1,T3,... selects gates.
using Test
using LinearAlgebra
using Titan
using Titan.Constants
using Titan.Config
using Titan.State
using Titan.FreeEnergyEOS
using Titan.MultigroupRad
using Titan.MultigroupOpacity
using Titan.PrimordialNet
using Titan.HighTOpacity
using Titan.BezierVEF
using Titan.Residuals
using Titan.NewtonKrylov

const _VEF_ONLY = get(ENV, "TITAN_VEF_ONLY", "")
_vef_on(name) = isempty(_VEF_ONLY) || name in split(_VEF_ONLY, ",")

const _VEF_X = 0.75
const _VEF_Y = 0.25
const _VEF_EDGES = collect(DEFAULT_MG6_EDGES_EV)
const _VEF_OT = get_opacity_table(6, _VEF_EDGES)

"""Opacity arrays of the exact LTE (Saha) state (rho, T) with Planck group energies; `nothing` if the EOS solve fails."""
function _vef_lte(ρ, T)
    comp = FreeEnergyEOS._comp_from_xyz(ρ, _VEF_X, _VEF_Y, 0.0)
    eq = FreeEnergyEOS.equilibrate_comp(ρ, T, comp)
    eq.ok || return nothing
    nHt = comp.nH_tot; nHet = comp.nHe_tot
    x = [eq.nHp / nHt, 2eq.nH2 / nHt, eq.nHep / nHet, eq.nHepp / nHet]
    b_g = zeros(6); planck_group_fracs!(b_g, T, 6, _VEF_EDGES)
    E_eq = A_RAD * T^4 .* b_g
    r = primordial_rhs(ρ, T, x[1], x[2], x[3], x[4], E_eq, b_g, _VEF_OT.pt; X = _VEF_X, Y = _VEF_Y, dr = 1e14)
    sp = species_densities(ρ, _VEF_X, _VEF_Y, x...)
    χ = zeros(6); κP = zeros(6); κE = zeros(6); em = zeros(6); sg = zeros(6)
    eval_multigroup_opacity!(χ, κP, κE, em, ρ, T, E_eq, b_g, sp.nH, sp.nHp, sp.nH2, sp.nHe, sp.nHep, sp.nHepp, sp.ne, r.nHm,
                             _VEF_OT; X = _VEF_X, Y = _VEF_Y, lnK_Hm1 = r.lnK_Hm1, cr_trip = r.cr_trip, sig_s_out = sg)
    return (; sp, x, b_g, E_eq, χ, κP, κE, em, sg, r, xe = sp.ne / (sp.nH_tot + 2sp.nHe_tot))
end

# T4 reuses the stellar-regime helpers (_state_star_lte, _jv_gate); include them (top level, no gates run).
if _vef_on("T4") && !isdefined(@__MODULE__, :_jv_gate)
    withenv("TITAN_STELLAR_ONLY" => "NONE") do
        include(joinpath(@__DIR__, "test_stellar_regime.jl"))
    end
end

@testset "VEF source function and electron conduction (v2-prod-vef)" begin

    _vef_on("T1") && @testset "T1 isothermal LTE bath: S = B_g, f = 1/3, h = 0, g_out = 1/2" begin
        ntest = 0
        global _VEF_WORST = 0.0
        # tol: the LTE identity eta = 4 pi kappa_P B_g holds to the consistency of the SUPPLIED chemistry (EOS Saha solve vs the CR
        # atom): ~1e-9 in the first five states (MEASURED worst 1.04e-9); at (1, 1e4) and (1e-4, 3e4) the populations are Saha-exact
        # for the opacity routine and S = B_g holds to 1e-12 (MEASURED 1.2e-12).
        for (ρ, T, tol) in ((1e-10, 1e3, 2e-9), (1e-6, 1.5e3, 2e-9), (1e-2, 1.5e3, 2e-9), (1.0, 2e3, 2e-9), (1e2, 1e5, 2e-9),
                            (1.0, 1e4, 3e-12), (1e-4, 3e4, 3e-12))
            s = _vef_lte(ρ, T)
            @test s !== nothing
            s === nothing && continue
            for g in 1:6
                s.b_g[g] < 1e-12 && continue          # group carries < 1e-12 of the Planck energy: no weight, not asserted
                Bg = s.b_g[g] * SIGMA_SB * T^4 / π
                S = vef_source(s.em[g], s.κP[g], s.sg[g], s.E_eq[g], ρ, T)
                # S = B_g only as far as the opacity routine's own LTE identity (kappa_P B_g = emiss/4pi: CR net bound-free and
                # Milne emission, solved to the CR tolerance) holds: MEASURED worst S/B-1 is printed by the @info below; the same
                # floor as test_phase3's `c kappa_E E == emiss` at rtol 1e-9.
                @test abs(S / Bg - 1.0) <= tol
                # sigma_S > 0 in a bath changes nothing; sigma_S = 0 with J != B (E = 1/2, 2 E_eq) gives S = B (kappa_P net: no kappa_st term)
                for (fE, σ) in ((0.5, 0.0), (2.0, 0.0), (1.0, s.sg[g]), (0.5, s.sg[g] * 0.0))
                    Sx = vef_source(s.em[g], s.κP[g], σ, fE * s.E_eq[g], ρ, T)
                    @test abs(Sx / Bg - 1.0) <= tol
                end
                @test abs(vef_source(s.em[g], s.κP[g], 0.0, 0.5 * s.E_eq[g], ρ, T) - vef_source(s.em[g], s.κP[g], 0.0, 2.0 * s.E_eq[g], ρ, T)) <= 1e-14 * Bg   # exactly J-independent at sigma = 0
                global _VEF_WORST = max(_VEF_WORST, abs(S / Bg - 1.0))
                for τ in (1.0, 30.0)
                    nz = 40; R = τ / (ρ * s.χ[g])
                    r = collect(range(0.0, R; length = nz + 1))
                    f = zeros(nz); h = zeros(nz + 1)
                    res = bezier_eddfac!(f, h, r, fill(ρ * s.χ[g], nz), fill(S, nz); I_in = Bg, I_out = Bg,
                                         inner_reflect = true, spherical = true)
                    @test maximum(abs, f .- 1 / 3) <= 1e-9
                    @test maximum(abs, h[2:(end - 1)]) <= 1e-9
                    @test abs(res.g_out - 0.5) <= 1e-9
                    ntest += 1
                end
            end
        end
        @info "T1: worst |S/B_g - 1| over LTE states and groups = $(_VEF_WORST)"
        @test ntest >= 20
    end

    _vef_on("T1") && @testset "T1b inverted group (net kappa_P < 0): S finite, positive, continuous through kappa_P = 0" begin
        # ρ = 5.585e-5, T = 2.769e5 with the neutral H fraction f = 10^-k (He+ 1e-6): at f >~ 1e-3 group 4 absorbs (kappa_P > 0);
        # below, the CR populations are inverted (net bound-free gain, kappa_P < 0, as in the production-gates (ii) star IC).
        ρ = 5.585e-5; T = 2.769e5
        function zone(f)
            sp = species_densities(ρ, _VEF_X, _VEF_Y, 1 - f, 0.0, 1e-6, 1 - 2e-6)
            b_g = zeros(6); planck_group_fracs!(b_g, T, 6, _VEF_EDGES); E_g = A_RAD * T^4 .* b_g
            r = primordial_rhs(ρ, T, 1 - f, 0.0, 1e-6, 1 - 2e-6, E_g, b_g, _VEF_OT.pt; X = _VEF_X, Y = _VEF_Y, dr = 1e10)
            χ = zeros(6); κP = zeros(6); κE = zeros(6); em = zeros(6); sg = zeros(6)
            eval_multigroup_opacity!(χ, κP, κE, em, ρ, T, E_g, b_g, sp.nH, sp.nHp, sp.nH2, sp.nHe, sp.nHep, sp.nHepp, sp.ne, r.nHm,
                                     _VEF_OT; X = _VEF_X, Y = _VEF_Y, lnK_Hm1 = r.lnK_Hm1, cr_trip = r.cr_trip, sig_s_out = sg)
            return (; χ, κP, κE, em, sg, E_g, b_g)
        end
        S4(z) = vef_source(z.em[4], z.κP[4], z.sg[4], z.E_g[4], ρ, T)
        fs = 10.0 .^ range(-2.0, -3.0; length = 41)
        zs = [zone(f) for f in fs]
        κ4 = [z.κP[4] for z in zs]
        @test κ4[1] > 0 && κ4[end] < 0                 # the scan crosses kappa_P = 0 in group 4
        # bisect the zero of kappa_P in group 4 (in log f) and compare S just either side: a branch at kappa_P = 0 would jump O(1)
        i0 = findfirst(<(0), κ4)
        lo, hi = log10(fs[i0 - 1]), log10(fs[i0])           # kappa_P > 0 at lo, < 0 at hi (f decreasing)
        for _ in 1:60
            mid = 0.5 * (lo + hi)
            zone(10.0^mid).κP[4] > 0 ? (lo = mid) : (hi = mid)
        end
        zl = zone(10.0^lo); zh = zone(10.0^hi)
        @test zl.κP[4] > 0 && zh.κP[4] < 0 && abs(zl.κP[4]) < 1e-6 * maximum(κ4)
        @test zl.κP[4] + zl.sg[4] > 0 && zh.κP[4] + zh.sg[4] > 0
        @test isfinite(S4(zl)) && S4(zl) > 0 && S4(zh) > 0
        @test abs(S4(zh) / S4(zl) - 1) < 1e-6
        # deep inversion: S is finite and positive wherever kappa_P + sigma_S > 0; where it is not, the typed trial-failure error
        for z in zs
            if z.κP[4] + z.sg[4] > 0
                @test isfinite(S4(z)) && S4(z) > 0
            else
                @test_throws FreeEnergyEOS.EOSConvergenceError S4(z)
            end
        end
    end

    _vef_on("T1") && @testset "T1c H- induced term uses the Saha population: eta = kappa_net B at n(H-) = n*, analytic at 0.5 n*" begin
        # LTE state with a sizeable H- bound-free share (group 2: 0.7551-11.2 eV): kappa_net(f) = n* sigma (f - e^{-x}),
        # eta unchanged => kappa_P(f) = kappa_P(1) - (1-f) n* <sigma>_P / rho, so eta/(4 pi kappa_P(f) B_g) = kappa_P(1)/kappa_P(f).
        ρ, T = 1e-6, 6.0e3
        s = _vef_lte(ρ, T)
        @test s !== nothing
        if s !== nothing
            nHm_star = s.r.nHm
            pt = _VEF_OT.pt
            g = 2
            i1 = pt.g_start[g]; i2 = pt.g_start[g + 1] - 1
            kT = K_BOLTZ * T
            σ_sum = 0.0; w_sum = 0.0
            for q in i1:i2
                ν = pt.ν_nodes[q]
                B, _ = MultigroupOpacity._planck_B_dB_shifted(ν, pt.ν_nodes[i1], T)
                σ_sum += B * pt.w_dν[q] * pt.σ_hm[q]; w_sum += B * pt.w_dν[q]
            end
            f = 0.5
            b_g = zeros(6); planck_group_fracs!(b_g, T, 6, _VEF_EDGES); E_eq = A_RAD * T^4 .* b_g
            χ = zeros(6); κP = zeros(6); κE = zeros(6); em = zeros(6); sg = zeros(6)
            eval_multigroup_opacity!(χ, κP, κE, em, ρ, T, E_eq, b_g, s.sp.nH, s.sp.nHp, s.sp.nH2, s.sp.nHe, s.sp.nHep, s.sp.nHepp,
                                     s.sp.ne, f * nHm_star, _VEF_OT; X = _VEF_X, Y = _VEF_Y, lnK_Hm1 = s.r.lnK_Hm1,
                                     cr_trip = s.r.cr_trip, sig_s_out = sg)
            Bg = b_g[g] * SIGMA_SB * T^4 / π
            ratio_num = em[g] / (4π * κP[g] * Bg)
            ratio_ana = s.κP[g] / (s.κP[g] - (1 - f) * nHm_star * (σ_sum / w_sum) / ρ)
            @info "T1c H- bf at n(H-) = 0.5 n*: eta/(4 pi kappa_net B_g) = $ratio_num, analytic = $ratio_ana (LTE: $(s.em[g] / (4π * s.κP[g] * Bg)))"
            @test abs(s.em[g] / (4π * s.κP[g] * Bg) - 1) <= 1e-9
            @test isapprox(ratio_num, ratio_ana; rtol = 1e-6)
        end
    end

    _vef_on("T2") && @testset "T2 diffusion limit: photons (no conduction) + conductive flux = old folded flux" begin
        for (ρ, T) in ((1.0, 2e3), (1e2, 1e5), (1e-2, 1.5e3))
            T_p = T * (1 + 1e-7)
            sm = _vef_lte(ρ, T); sp_ = _vef_lte(ρ, T_p)
            @test sm !== nothing && sp_ !== nothing
            (sm === nothing || sp_ === nothing) && continue
            κc_m = kappa_cond_comp(ρ, T, _VEF_X, _VEF_Y, 1.0)
            κc_p = kappa_cond_comp(ρ, T_p, _VEF_X, _VEF_Y, 1.0)
            dm = 1e30; A = 3e26; Mj = dm; slab = true
            # photon diffusion flux of the group rows (f = 1/3): F_g = -(c/3) A (E_p - E_m) / (M_j chi_if), E = Planck group energies
            F_new_rad = 0.0; F_old = 0.0
            for g in 1:6
                dE = sp_.E_eq[g] - sm.E_eq[g]
                χi = interface_chi(sm.χ[g], sp_.χ[g], dm, dm, A, slab)
                F_new_rad += -(C_LIGHT / 3) * A * dE / (Mj * χi)
                # OLD model: conduction folded into every group, chi_old = 1/(1/chi + 1/kappa_cond)
                χo_m = 1 / (1 / sm.χ[g] + 1 / κc_m); χo_p = 1 / (1 / sp_.χ[g] + 1 / κc_p)
                χoi = interface_chi(χo_m, χo_p, dm, dm, A, slab)
                F_old += -(C_LIGHT / 3) * A * dE / (Mj * χoi)
            end
            F_cond = electron_conduction_flux(T, T_p, κc_m, κc_p, dm, dm, A)
            F_total = F_new_rad + F_cond
            @test isapprox(F_total, F_old; rtol = 1e-6)
            # continuum statement: -(4 a c T^3 / 3 rho) (1/kappa_R,rad + 1/kappa_cond) dT/dr, dr = M_j / (rho A)
            Tm = 0.5 * (T + T_p); w = zeros(6); planck_dB_group_fracs!(w, Tm, 6, _VEF_EDGES)
            invκR = sum(w ./ (0.5 .* (sm.χ .+ sp_.χ))) / sum(w)
            κc_mid = kappa_cond_comp(ρ, Tm, _VEF_X, _VEF_Y, 1.0)
            F_cont = -(4 * A_RAD * C_LIGHT * Tm^3 / (3ρ)) * (invκR + 1 / κc_mid) * (T_p - T) * ρ * A / Mj
            @test isapprox(F_total, F_cont; rtol = 1e-6)
            @test F_cond < 0 && F_new_rad < 0           # both down the gradient
        end
    end

    _vef_on("T3") && @testset "T3 degeneracy corrections use the free-electron density" begin
        for (ρ, T) in ((1e-8, 4e3), (1e-2, 1e5), (1.0, 1e5), (1e2, 1e7), (3e2, 1e8))
            sp = species_densities(ρ, _VEF_X, _VEF_Y, 1.0, 0.0, 0.0, 1.0)      # fully ionized H and He
            ρe = electron_mass_density(sp.ne, _VEF_X, _VEF_Y)
            @test isapprox(ρe, ρ; rtol = 1e-14)
            @test isapprox(degen_factor(ρe, T), degen_factor(ρ, T); rtol = 1e-14)
            f_ff(r) = 1 / (1 + HighTOpacity.FF_B * 2.7e11 * r / (T * T))^HighTOpacity.FF_P
            @test isapprox(f_ff(ρe), f_ff(ρ); rtol = 1e-14)
            # neutral gas: no free electrons, no degeneracy correction; half ionized H (He neutral): ρ_e scales with n_e
            spn = species_densities(ρ, _VEF_X, _VEF_Y, 0.0, 0.0, 0.0, 0.0)
            @test electron_mass_density(spn.ne, _VEF_X, _VEF_Y) == 0.0
            @test degen_factor(electron_mass_density(spn.ne, _VEF_X, _VEF_Y), T) == 1.0
            sph = species_densities(ρ, _VEF_X, _VEF_Y, 0.5, 0.0, 0.0, 0.0)
            @test isapprox(electron_mass_density(sph.ne, _VEF_X, _VEF_Y), 0.5 * sph.nH_tot / (_VEF_X / M_H + 2 * _VEF_Y / M_HE); rtol = 1e-12)
        end
        # eval_multigroup_opacity! itself, dense PARTIALLY ionized hot gas (rho = 1e2, T = 1e7, x_H+ = 0.5, He fully ionized): the
        # E-weighted scattering opacity recovered from the outputs, sigma_S = sigma_eff kappa_E/(chi - sigma_eff), is the Thomson
        # n_e sigma_T f_KN degen(rho_e)/rho in the groups above the Lyman limit (no Rayleigh there).  Using rho instead of rho_e
        # changes it by 10 %.
        for xHp in (0.5, 1.0 - 1e-8)
            ρ = 1e2; T = 1e7
            sp = species_densities(ρ, _VEF_X, _VEF_Y, xHp, 0.0, 0.0, 1.0)
            b_g = zeros(6); planck_group_fracs!(b_g, T, 6, _VEF_EDGES); E_g = A_RAD * T^4 .* b_g
            r = primordial_rhs(ρ, T, xHp, 0.0, 0.0, 1.0, E_g, b_g, _VEF_OT.pt; X = _VEF_X, Y = _VEF_Y, dr = 1e10)
            χ = zeros(6); κP = zeros(6); κE = zeros(6); em = zeros(6); sg = zeros(6)
            eval_multigroup_opacity!(χ, κP, κE, em, ρ, T, E_g, b_g, sp.nH, sp.nHp, sp.nH2, sp.nHe, sp.nHep, sp.nHepp, sp.ne, r.nHm,
                                     _VEF_OT; X = _VEF_X, Y = _VEF_Y, lnK_Hm1 = r.lnK_Hm1, cr_trip = r.cr_trip, sig_s_out = sg)
            ρe = electron_mass_density(sp.ne, _VEF_X, _VEF_Y)
            thom = sp.ne * SIGMA_T * HighTOpacity.thermal_factor(T)
            for g in 4:6
                σS = sg[g]                # E-weighted scattering opacity itself
                @test isapprox(σS * ρ, thom * degen_factor(ρe, T); rtol = 1e-10)
                xHp == 0.5 && @test abs(σS * ρ / (thom * degen_factor(ρ, T)) - 1) > 0.05    # would fail with rho in place of rho_e
            end
        end
        # kappa_cond itself is the published fully-ionized quantity: unchanged by the opacity routine (checked: pure function of (rho, T, X, Y))
        @test kappa_cond_comp(1.0, 1e5, _VEF_X, _VEF_Y, 1.0) > 0
    end

    if _vef_on("T4")
        @testset "T4 J.v (AD vs 5-point FD) on a stellar-regime polytrope with conduction" begin
            # 1 Msun / 1 Rsun n = 1.5: K_cond/K_rad (= kappa_R,rad/kappa_cond) MEASURED up to 1.8e-3 in the outer zone (rho = 9e-2,
            # T = 3.8e5, x_e = 0.92, partially ionized), so the conductive flux divergence is a visible part of the T row
            # (S4's 10 Msun n=1.5: 1e-7).  The denser 3 Msun 1 Rsun n=3 core (K ratio 2.4e-3) is not used: its trace-species kinetics
            # rows (x_chem[2], [5], [6] at node 7: H2, D+, HD in a fully ionized zone) fail the FD check (error ~1), which is unrelated to conduction (it only enters the T row).
            st, cfg, bc, tff = _state_star_lte(; nz = 16, M = 1.0 * M_SUN, R = 1.0 * R_SUN, n_poly = 1.5)
            g = _jv_gate("T4 1 Msun 1 Rsun n=1.5", st, cfg, bc, 1e-3 * tff, 1.0)
            @test g.nonfinite == 0
            @test isempty(g.unexplained)
        end
    end

    # ---- T5: conduction-only planar slab through residual! --------------------------------------------------
    _vef_on("T5") && @testset "T5 conduction-only slab: T-row divergence" begin
        cfg = TitanConfig(mesh = MeshConfig(geometry = :planar, mode = :lagrangian, regular_centre = false),
            hydro = HydroConfig(gravity = :none, av_coeff = 0.0), radiation = RadiationConfig(enabled = false),
            microphysics = MicrophysicsConfig(eos = :ideal, gamma_ideal = 5 / 3, opacity = :stellar_z0, kinetics = :none,
                include_deuterium = false, include_h2_ali = false, include_nucnet = false, include_neutrinos = false),
            convection = ConvectionConfig(enabled = false))
        nz = 12; L = 1e10; ρ0 = 30.0; T0 = 4e6
        st = SimState(nz, cfg)
        st.r .= collect(range(0.0, L; length = nz + 1)); st.rho .= ρ0
        xc = 0.5 .* (st.r[1:end-1] .+ st.r[2:end])
        a = 2e-3
        st.T .= T0 .* (1 .+ a .* (xc ./ L) .^ 2) .^ 0.25         # T^4 = T0^4 (1 + a (x/L)^2)
        st.u .= 0.0
        st.m .= [0.0; cumsum(st.rho .* diff(st.r))]
        bc = BoundarySpec(inner_kind = :wall, outer_kind = :wall)
        old = build_old_stage(st, cfg); sc = compute_scales(st, cfg); Lay = EqLayout(cfg)
        n = Lay.neqn * (nz + 1); R = zeros(n)
        residual!(R, zeros(n), st, old, sc, cfg, bc, Lay, 1e3, 1.0)
        dm = st.rho .* diff(st.r)
        κc = [kappa_cond_comp(st.rho[k], st.T[k], cfg.microphysics.x_primordial, cfg.microphysics.y_primordial, 1.0) for k in 1:nz]
        F = zeros(nz + 1)
        for j in 2:nz   # exact series resistance of the half zones (mass-weighted arithmetic kappa_cond), planar A = 1
            F[j] = -(4 * SIGMA_SB / 3) * (st.T[j]^4 - st.T[j - 1]^4) / (0.5 * (κc[j - 1] * dm[j - 1] + κc[j] * dm[j]))
        end
        rowT(k) = R[(k - 1) * Lay.neqn + Lay.it]
        for k in 1:nz
            @test isapprox(rowT(k), F[k + 1] - F[k]; rtol = 1e-10, atol = 1e-12 * abs(F[2]))     # conservative divergence, F = 0 at both ends
        end
        @test isapprox(sum(rowT(k) for k in 1:nz), 0.0; atol = 1e-10 * abs(F[2]))                # no net source: zero boundary flux
        # continuum: dF/dx = -(4 sigma / (3 rho kappa_c)) d^2(T^4)/dx^2, (T^4)'' = 2 a T0^4 / L^2, kappa_c ~ const to a*x^2/L^2*O(1) = 2e-3
        for k in 3:(nz - 2)
            ana = -(4 * SIGMA_SB / (3 * ρ0 * κc[k])) * 2 * a * T0^4 / L^2 * (st.r[k + 1] - st.r[k])
            @test isapprox(rowT(k), ana; rtol = 1e-2)
        end
    end

    # ---- T6: Jacobian with K_cond/K_rad >= 0.1 --------------------------------------------------------------
    _vef_on("T6") && @testset "T6 J.v on a conduction-dominated state (K_cond/K_rad >= 0.1)" begin
        cfg = TitanConfig(mesh = MeshConfig(geometry = :planar, mode = :lagrangian, regular_centre = false),
            hydro = HydroConfig(gravity = :none, av_coeff = 2.0), radiation = RadiationConfig(enabled = false),
            microphysics = MicrophysicsConfig(eos = :ideal, gamma_ideal = 5 / 3, opacity = :stellar_z0, kinetics = :none,
                include_deuterium = false, include_h2_ali = false, include_nucnet = false, include_neutrinos = false),
            convection = ConvectionConfig(enabled = false))
        nz = 12; st = SimState(nz, cfg)
        st.r .= collect(range(0.0, 1e10; length = nz + 1))
        st.rho .= [1e2 * (1 + 0.1 * cos(k)) for k in 1:nz]
        st.T .= [3e6 * (1 + 0.2 * sin(k)) for k in 1:nz]
        st.u .= [0.0; [1e3 * sin(j) for j in 2:nz]; 0.0]
        st.m .= [0.0; cumsum(st.rho .* diff(st.r))]
        # K_cond/K_rad = kappa_R,rad / kappa_cond
        ratios = [stellar_z0_kappas(st.rho[k], st.T[k], cfg.microphysics.x_primordial)[1] /
                  kappa_cond_comp(st.rho[k], st.T[k], cfg.microphysics.x_primordial, cfg.microphysics.y_primordial, 1.0) for k in 1:nz]
        @test minimum(ratios) >= 0.1
        bc = BoundarySpec(inner_kind = :wall, outer_kind = :wall)
        old = build_old_stage(st, cfg)
        st.rho .*= 1.02; st.T .*= 0.99
        chk = nkcheck(st, old, cfg, bc, 1e2, 0.5)
        @info "T6 K_cond/K_rad in [$(minimum(ratios)), $(maximum(ratios))]: nkcheck max_rel_err=$(chk.max_rel_err) plateau_ok=$(chk.plateau_ok)"
        @test chk.ad_repeat_err == 0.0
        @test chk.max_rel_err < 1e-6
    end
end
