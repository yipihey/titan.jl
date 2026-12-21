module IFrontClosureTests

using Test
using ForwardDiff
using Titan
using Titan.Constants
using Titan.Config
using Titan.MultigroupRad: interface_chi, flux_tie_weight
using Titan.Residuals: _absorbing_front_chi, _face_tie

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

        # 2. Outgoing H- stellar photosphere (chi_up >> chi_dn, h = +0.55): bit-identical to SLABFLUX (n = ∞ SG)
        c_ph_old = interface_chi(10.0, 1.0e-3, 4e28, 4e28, 1e26, true)
        c_ph_new = _absorbing_front_chi(10.0, 1.0e-3, 0.10, 1.0e-4, 4e28, 4e28, 1e26, 0.55, true)
        c_ph_sg  = log(10.0 / 1.0e-3) / (1.0 / 1.0e-3 - 1.0 / 10.0)
        @test c_ph_new === c_ph_old
        @test isapprox(c_ph_old, c_ph_sg; rtol = 1.0e-3)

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
    end
end

end # module
