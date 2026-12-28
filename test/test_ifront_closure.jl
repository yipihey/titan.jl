module IFrontClosureTests

using Test
using ForwardDiff
using Titan
using Titan.Constants
using Titan.Config
using Titan.MultigroupRad: interface_chi, flux_tie_weight
using Titan.Residuals: _absorbing_front_chi, _face_tie

@testset "Planar constant-flux diffusion" begin
    # The steady first moment integrates dP = -(F/c) χ dΣ. Use one
    # unit of column between point samples and unit area. Both half
    # columns sum to one even when the face is off centre.
    for (left,right) in ((0.25,1.75),(1.,1.),(1.75,0.25))
        for b in (-0.75,0.,2.)
            # χ(Σ) = 10/(1+bΣ)^2 has integral 10/(1+b).
            chi = interface_chi(10.,10/(1+b)^2,left,right,1.,true)
            @test chi ≈ 10/(1+b)
        end
        # Constant half-zone values require optical depths in series.
        @test interface_chi(2.,12.,left,right,1.,false) ≈ left+6right
        @test interface_chi(0.002,0.012,left,right,1.,true) ≈ 0.001left+0.006right
    end
    # On a different smooth profile, χ(Σ)=10 exp(Σ), measure the
    # convergence order of the inferred flux on uniform thick slabs.
    function flux_error(n)
        depth = sum(interface_chi(10exp(i/n),10exp((i+1)/n),1/n,1/n,1.,true)/n for i in 0:n-1)
        abs(10expm1(1.)/depth-1)
    end
    @test log2(flux_error(8)/flux_error(16)) ≈ 2 atol=0.001
end

@testset "Transparent-to-opaque absorbing front closure" begin
    @testset "Exact diffusive, photospheric, scattering, and I-front limits" begin
        A_j  = 7.08e32
        dm_m = 4.2e30
        dm_p = 1.50e32
        M_j  = 0.5 * (dm_m + dm_p)

        # 1. Diffusive interior (|h| <= 0.10): bit-identical to SLABFLUX interface_chi
        for h in (-0.10, -0.03, 0.0, 0.03, 0.10)
            c_old = interface_chi(0.40, 0.42, 1e32, 1e32, 1e22, true)
            c_new = _absorbing_front_chi(0.40, 0.42, 0.34, 0.34, 1e32, 1e32, 1e22, h, true)
            @test c_new === c_old
        end

        # 2. Outgoing H- stellar photosphere (chi_up >> chi_dn, h = +0.55): bit-identical to SLABFLUX (n = 2 geometric)
        c_ph_old = interface_chi(10.0, 1.0e-3, 4e28, 4e28, 1e26, true)
        c_ph_new = _absorbing_front_chi(10.0, 1.0e-3, 0.10, 1.0e-4, 4e28, 4e28, 1e26, 0.55, true)
        c_ph_geo = sqrt(10.0 * 1.0e-3)
        @test c_ph_new === c_ph_old
        @test isapprox(c_ph_old, c_ph_geo; rtol = 1.0e-12)

        # 3. Outgoing H II ionization front (thin cavity -> thick cold neutral absorber, h >= 0.50):
        #    tau_face = M_j * chi / A_j must collapse from >1e4 (arithmetic) to tau_m + tau_{s,p} + 1.0 (~1.015)
        c_if_ari = interface_chi(0.350, 1.54e6, dm_m, dm_p, A_j, false)
        c_if_new = _absorbing_front_chi(0.350, 1.54e6, 0.348, 0.13, dm_m, dm_p, A_j, 0.95, true)
        tau_ari  = M_j * c_if_ari / A_j
        tau_new  = M_j * c_if_new / A_j
        tau_exp  = 0.350 * (0.5 * dm_m / A_j) + 0.13 * (0.5 * dm_p / A_j) + 1.0
        @test tau_ari > 1.0e4
        @test isapprox(tau_new, tau_exp; rtol = 1.0e-3)

        # 4. Incoming UV ionization front (exact directional symmetry under m <-> p, h -> -h)
        c_in_new = _absorbing_front_chi(1.54e6, 0.350, 0.13, 0.348, dm_p, dm_m, A_j, -0.95, true)
        @test isapprox(c_in_new, c_if_new; rtol = 1.0e-14)

        # 5. Pure Thomson scattering jump (sig == chi, zero absorption): bit-identical to SLABFLUX
        c_es_new = _absorbing_front_chi(0.34, 3.40, 0.34, 3.40, dm_m, dm_p, A_j, 0.95, true)
        c_es_old = interface_chi(0.34, 3.40, dm_m, dm_p, A_j, true)
        @test c_es_new === c_es_old

        # 6. Optically thick upstream interior (tau_up >= 1.0, e.g. steep Wien-tail |h| > 0.10): bit-identical to SLABFLUX
        c_th_old = interface_chi(0.40, 40.0, 1.0e32, 1.0e32, 1.0e25, true)
        c_th_new = _absorbing_front_chi(0.40, 40.0, 0.34, 0.34, 1.0e32, 1.0e32, 1.0e25, 0.65, true)
        @test c_th_new === c_th_old

        # 7. Translucent/scattering-thick ionized Strömgren front (e.g. He III -> He II inside H II envelope:
        #    tau_m ~ 5.35 > 1.0, h ~ 6e-4, E_m >> E_p):
        #    attenuates excess downstream absorption dkap = kap_a_p - kap_a_m to 1/M_p while keeping chi_p_e >= chi_m,
        #    eliminating the tau_if ~ 132 geometric-mean wall AND preserving strict monotonicity d(avchi)/d(chi_p) > 0
        A_he  = 1.09e27
        dm_he_m = 6.42e27
        dm_he_p = 6.13e27
        M_he  = 0.5 * (dm_he_m + dm_he_p)
        M_he_p = 0.5 * dm_he_p / A_he
        c_he_old = interface_chi(0.994, 534.9, dm_he_m, dm_he_p, A_he, true)
        c_he_new = _absorbing_front_chi(0.994, 534.9, 0.348, 0.340, dm_he_m, dm_he_p, A_he, 6.0e-4, true,
                                        222.3, 0.232, 1.2e12, 1.06e12, 0.646, 551.6)
        tau_he_old = M_he * c_he_old / A_he
        tau_he_new = M_he * c_he_new / A_he
        chi_p_e_exp = 0.340 + (0.994 - 0.348) + 1.0 / M_he_p
        tau_he_exp = M_he * sqrt(0.994 * chi_p_e_exp) / A_he
        @test tau_he_old > 100.0
        @test isapprox(tau_he_new, tau_he_exp; rtol = 1.0e-4)

        # 8. Incoming translucent/scattering-thick Strömgren front symmetry under m <-> p, h -> -h
        c_he_in = _absorbing_front_chi(534.9, 0.994, 0.340, 0.348, dm_he_p, dm_he_m, A_he, -6.0e-4, true,
                                       0.232, 222.3, 1.06e12, 1.2e12, 551.6, 0.646)
        @test isapprox(c_he_in, c_he_new; rtol = 1.0e-14)

        # 9. LTE diffusive stellar interior (E_m / E_p <= exp(0.20), or tau_a_m >= 600, or outgoing photosphere):
        #    15-arg overload remains bit-identical (`===`) to SLABFLUX `interface_chi`
        c_lte_slab = interface_chi(0.80, 25.0, 1.0e28, 1.0e28, 1.0e27, true)
        # (a) Gentle LTE radiation gradient (`E_m / E_p = 1.15 <= exp(0.20)`)
        c_lte_em = _absorbing_front_chi(0.80, 25.0, 0.34, 0.34, 1.0e28, 1.0e28, 1.0e27, 0.01, true,
                                        100.0, 100.0 / 1.15, 1.0e14, 1.0e14, 0.46, 24.66)
        @test c_lte_em === c_lte_slab
        # (b) Deep opaque upstream core (`tau_a_m = 700 >= 600`)
        c_deep_slab = interface_chi(1.34, 40.0, 1.4e30, 1.4e30, 1.0e27, true)
        c_deep_new  = _absorbing_front_chi(1.34, 40.0, 0.34, 0.34, 1.4e30, 1.4e30, 1.0e27, 0.01, true,
                                           100.0, 1.0, 1.0e12, 0.0, 1.0, 39.66)
        @test c_deep_new === c_deep_slab
        # (c) Outgoing photosphere (`chi_m >> chi_p`, `E_m >> E_p`)
        c_ph15 = _absorbing_front_chi(10.0, 1.0e-3, 0.10, 1.0e-4, 4e28, 4e28, 1e26, 0.55, true,
                                      1.0e5, 10.0, 1.0e18, 1.0e8, 9.9, 9.0e-4)
        @test c_ph15 === c_ph_old

        # 10. Global monotonicity across the optically thick ionization curve (`tau_sum >= 0.50`):
        #     d(avchi)/d(chi_p) > 0 for dtau < 25 (saturating to +0.0 at Float64 exp(-dtau) underflow for dtau >> 37),
        #     and everywhere >= min(0.0, d(interface_chi)/d(chi_p)) -> zero S-curve folds!
        for (cm, sm, sp, dmm, dmp, Aj, hval, Em, Ep) in (
                (0.350, 0.348, 0.130, 7.5e31,  dm_p,    A_j,  0.95,   100.0, 0.01),
                (0.994, 0.348, 0.348, dm_he_m, dm_he_p, A_he, 6.0e-4, 222.3, 0.232),
                (3.021, 0.348, 0.348, 6.13e27, 5.70e27, A_he, 0.0085, 46.97, 3.636),
            )
            Mm_loc = 0.5 * dmm / Aj
            Mp_loc = 0.5 * dmp / Aj
            for lcp in range(log(max(sp + 1e-4, 0.2 * cm)), log(1.0e5 * cm); length = 200)
                cp = exp(lcp)
                deriv = ForwardDiff.derivative(x -> _absorbing_front_chi(
                    cm, x, sm, sp, dmm, dmp, Aj, hval, true, Em, Ep, 1.0e12, 3.39e12, cm - sm, max(x - sp, 0.0)), cp)
                deriv_slab = ForwardDiff.derivative(x -> interface_chi(cm, x, dmm, dmp, Aj, true), cp)
                tau_sum_loc = cm * Mm_loc + cp * Mp_loc
                dtau_loc = Mp_loc * max((cp - sp) - (cm - sm), 0.0)
                if tau_sum_loc >= 0.50
                    @test isfinite(deriv) && (dtau_loc < 25.0 ? deriv > 0.0 : deriv >= 0.0)
                else
                    @test isfinite(deriv) && deriv >= min(0.0, deriv_slab)
                end
            end
        end
    end

    @testset "Directional upstream _face_tie prevents cavity damming while preserving photosphere" begin
        rad = RadiationConfig(flux_tie_lo = 0.1, flux_tie_hi = 1.0)
        r   = [1.0e14, 1.2e14, 1.44e14]
        # Outgoing I-front: zone 1 thin (tau ~ 1e-3), zone 2 thick absorber (tau ~ 1e5), h = +0.85
        d   = [1.0e-18, 1.0e-13]
        chi = reshape([0.35, 1.5e6], 1, 2)
        h_out = reshape([0.0, 0.85, 0.85], 1, 3)
        w_out = (; rθ = r, dθ = d, chi_m = chi, h_edd = h_out)
        @test _face_tie(w_out, 1, 2, rad) == 1.0

        # Outgoing photosphere: zone 1 thick emitter (tau ~ 20), zone 2 thin atmosphere (tau ~ 1e-3), h = +0.55
        d_ph   = [1.0e-7, 1.0e-12]
        chi_ph = reshape([10.0, 0.05], 1, 2)
        h_ph   = reshape([0.0, 0.55, 0.55], 1, 3)
        w_ph   = (; rθ = r, dθ = d_ph, chi_m = chi_ph, h_edd = h_ph)
        @test _face_tie(w_ph, 1, 2, rad) == 0.0

        # Diffusive interior (h = 0.02): exact match to arithmetic pair depth
        h_int = reshape([0.0, 0.02, 0.0], 1, 3)
        w_int = (; rθ = r, dθ = [1.0e-12, 2.0e-12], chi_m = reshape([0.01, 0.02], 1, 2), h_edd = h_int)
        dm1 = w_int.dθ[1] * w_int.chi_m[1, 1] * (r[2] - r[1])
        dm2 = w_int.dθ[2] * w_int.chi_m[1, 2] * (r[3] - r[2])
        @test _face_tie(w_int, 1, 2, rad) === flux_tie_weight(0.5 * (dm1 + dm2), 0.1, 1.0)
    end

    @testset "Global ForwardDiff vs centered FD smoothness across transition ramps" begin
        A_j = 1.0e30
        for h0 in (-0.60, -0.40, -0.25, -0.10, 0.0, 0.10, 0.25, 0.40, 0.65),
            (cm, cp) in ((0.35, 0.35), (0.35, 0.70), (0.35, 1.0e5), (1.0e4, 0.35))
            f_vec(v) = _absorbing_front_chi(v[1], v[2], 0.30 * min(v[1], 1.0), 0.30 * min(v[2], 1.0),
                                            v[3], v[4], A_j, v[5], true)
            x0 = [cm, cp, 2.0e29, 5.0e30, h0]
            g_ad = ForwardDiff.gradient(f_vec, x0)
            for i in eachindex(x0)
                eps_i = 1.0e-6 * max(abs(x0[i]), 1.0e-2)
                xp = copy(x0); xp[i] += eps_i
                xm = copy(x0); xm[i] -= eps_i
                g_fd = (f_vec(xp) - f_vec(xm)) / (2.0 * eps_i)
                @test isfinite(g_ad[i])
                @test isapprox(g_ad[i], g_fd; rtol = 5.0e-5, atol = 1.0e-8 * max(cm, cp))
            end
        end

        # 15-argument overload: smooth AD == FD across `_log_ratio_ramp` interior & boundary points,
        # plus exact finiteness at cold Wien-tail `emiss == 0.0` and `E == 1e-250`
        A15 = 1.09e27
        for (Em, Ep, em_m, em_p) in (
                (222.3, 0.232, 1.2e12, 1.06e12),
                (10.0,  5.0,   1.0e12, 2.5e13),   # inside E_m/E_p and c*kap_E*E_m/emiss_p ramps
                (5.0,   10.0,  2.5e13, 1.0e12),   # incoming ramp
                (222.3, 1.0e-250, 1.2e12, 0.0),   # cold Wien-tail zero emissivity & floor E
            ),
            (cm, cp) in ((0.994, 534.9), (0.994, 3.0), (534.9, 0.994))
            f15(v) = _absorbing_front_chi(
                v[1], v[2], 0.34, 0.34, v[3], v[4], A15, v[5], true,
                v[6], v[7], v[8], v[9], max(v[1] - 0.34, 0.0), max(v[2] - 0.34, 0.0))
            x15 = [cm, cp, 6.42e27, 6.13e27, 6.0e-4, Em, Ep, em_m, em_p]
            g15 = ForwardDiff.gradient(f15, x15)
            @test all(isfinite, g15)
            if em_p > 0.0 && Ep > 1.0e-100
                for i in eachindex(x15)
                    eps_i = 1.0e-6 * max(abs(x15[i]), 1.0e-4)
                    xp = copy(x15); xp[i] += eps_i
                    xm = copy(x15); xm[i] -= eps_i
                    g_fd = (f15(xp) - f15(xm)) / (2.0 * eps_i)
                    @test isapprox(g15[i], g_fd; rtol = 5.0e-5, atol = 1.0e-8 * max(cm, cp))
                end
            end
        end
    end
end

end # module
