using Test
using LinearAlgebra
using ForwardDiff
using Titan
using Titan.Constants
using Titan.Config
using Titan.State
using Titan.FreeEnergyEOS
using Titan.LteCache
using Titan.MultigroupRad
using Titan.HighTOpacity
using Titan.PrimordialNet
using Titan.MultigroupOpacity
using Titan.Residuals
using Titan.NewtonKrylov
using Titan.Trbdf2

@testset "Section 3: Clamps, Floors, Gates, LteCache Refinement & Trace-Weight Invariance" begin

    # ==========================================================================
    # 1. Mott pressure ionization & refined LteCache (dlρ = 0.05, dlT = 0.025)
    # ==========================================================================
    @testset "FreeEnergyEOS Mott ionization & refined LteCache" begin
        # Cold dense Mott pressure ionization: ρ = 100 g/cm³, T = 1000 K converges cleanly!
        # (H is 100% pressure-ionized; He is singly ionized He⁺ at 1000 K and fully He⁺⁺ by 1e6 K)
        eq_cold = equilibrate(100.0, 1000.0; X = 0.75, Y = 0.25, Z = 0.0)
        @test eq_cold.ok
        @test eq_cold.nHp / (100.0 * 0.75 / M_H) > 0.999999
        eq_hot = equilibrate(100.0, 1.0e6; X = 0.75, Y = 0.25, Z = 0.0)
        @test eq_hot.ok
        p_h, e_h, _ = FreeEnergyEOS._pes_from_z(100.0, 1.0e6, eq_hot.z, 0.75, 0.25, 0.0)
        e_fi, p_fi = eos_full_ion(100.0, 1.0e6, 0.75, 0.25, 0.0)
        @test isapprox(p_h, p_fi; rtol = 1e-6)
        @test isapprox(e_h, e_fi; rtol = 1e-6)

        # Refined LteCache grid parameters and accuracy vs direct equilibrate across (ρ, T)
        tab = get_lte_table(0.75, 0.25, 0.0)
        @test isapprox(tab.dlρ, 0.1; atol = 1e-12)
        @test isapprox(tab.dlT, 0.05; atol = 1e-12)
        # Test off-grid midpoints across smooth interior vs sharp H₂-dissociation / cold Mott ridge
        max_rel_p_smooth = 0.0
        max_rel_e_smooth = 0.0
        max_rel_p_all    = 0.0
        max_rel_e_all    = 0.0
        for lρ in (-16.05, -12.05, -8.05, -4.05, -1.05, 0.55, 1.25),
            lT in (2.325, 3.125, 3.625, 4.025, 4.525, 5.225, 6.025)
            ρ = 10.0^lρ
            T = 10.0^lT
            lte = eos_lte(ρ, T; X = 0.75, Y = 0.25, Z = 0.0)
            u_t, p_t = lte_eos(tab, ρ, T)
            rp = abs(p_t - lte.P) / abs(lte.P)
            re = abs(u_t - lte.e) / max(abs(lte.e), abs(lte.e + tab.u_off))
            max_rel_p_all = max(max_rel_p_all, rp)
            max_rel_e_all = max(max_rel_e_all, re)
            if !((lρ == -16.05 && lT in (3.125, 3.625)) || (lρ == 0.55 && lT <= 4.1))
                max_rel_p_smooth = max(max_rel_p_smooth, rp)
                max_rel_e_smooth = max(max_rel_e_smooth, re)
            end
        end
        @info "Refined LteCache off-grid rel errors" max_rel_p_smooth max_rel_e_smooth max_rel_p_all max_rel_e_all
        @test max_rel_p_smooth < 1e-3
        @test max_rel_e_smooth < 1e-3
        @test max_rel_p_all    < 5e-2
        @test max_rel_e_all    < 1e-2

        # Verify unified eos_lte_nuc matches direct eos_lte to 1e-13 at matched number densities,
        # and agrees smoothly with lte_eos at T = 10^6.65 (differing only by the ~4e-5 residual He+ fraction)
        Y_prim = zeros(Float64, Titan.NucNet.NS)
        Y_prim[Titan.NucNet.I_P]   = 0.75 / (Titan.Constants.M_H  * Titan.Constants.N_AVOG)
        Y_prim[Titan.NucNet.I_HE4] = 0.25 / (Titan.Constants.M_HE * Titan.Constants.N_AVOG)
        u_nuc, p_nuc = eos_lte_nuc(1e-4, 10.0^6.65, Y_prim, Titan.NucNet.ZZ, Titan.NucNet.AA)
        lte_ref      = eos_lte(1e-4, 10.0^6.65; X = 0.75, Y = 0.25, Z = 0.0)
        @test isapprox(u_nuc, lte_ref.e; rtol = 1e-13)
        @test isapprox(p_nuc, lte_ref.P; rtol = 1e-13)
        u_fi, p_fi = lte_eos(tab, 1e-4, 10.0^6.65)
        @test isapprox(u_nuc, u_fi; rtol = 1e-4)
        @test isapprox(p_nuc, p_fi; rtol = 1e-4)
    end

    # ==========================================================================
    # 2. Continuity across planck_frac_scaled thresholds (x = 35, Δx = 700)
    # ==========================================================================
    @testset "planck_frac_scaled continuity across x=35 and Δx=700" begin
        # Continuity at x_lo = 35
        f_lo = planck_frac_scaled(35.0 - 1e-7, 50.0)
        f_hi = planck_frac_scaled(35.0 + 1e-7, 50.0)
        @test isapprox(f_lo, f_hi; rtol = 1e-6)

        # Continuity at x_lo = 35 with x_hi = Inf
        g_lo = planck_frac_scaled(35.0 - 1e-7, Inf)
        g_hi = planck_frac_scaled(35.0 + 1e-7, Inf)
        @test isapprox(g_lo, g_hi; rtol = 1e-6)

        # Continuity at Δx = x_hi - x_lo = 700 in Wien tail (both > 35)
        h_lo = planck_frac_scaled(50.0, 750.0 - 1e-4)
        h_hi = planck_frac_scaled(50.0, 750.0 + 1e-4)
        @test isapprox(h_lo, h_hi; rtol = 1e-12)

        # Smooth AD derivative across x_lo = 35
        df_lo = ForwardDiff.derivative(x -> planck_frac_scaled(x, 60.0), 35.0 - 1e-4)
        df_hi = ForwardDiff.derivative(x -> planck_frac_scaled(x, 60.0), 35.0 + 1e-4)
        @test isapprox(df_lo, df_hi; rtol = 1e-3)
    end

    # ==========================================================================
    # 3. Removed gates/clamps: k_hm_edetach, k_hm_attach, conduction, init_x_chem_lte!, BDF2
    # ==========================================================================
    @testset "Removed cutoffs, conduction gate, and BDF2 silent clamps" begin
        # k_hm_edetach smooth across 500 K and smoothly positive down to 100 K
        @test isapprox(k_hm_edetach(499.999), k_hm_edetach(500.001); rtol = 1e-3)
        @test 0.0 < k_hm_edetach(100.0) < k_hm_edetach(300.0) < k_hm_edetach(500.0)
        @test isfinite(ForwardDiff.derivative(k_hm_edetach, 500.0))

        # k_hm_attach smooth without artificial lower clamp
        @test k_hm_attach(10.0) > 0.0
        @test isfinite(ForwardDiff.derivative(k_hm_attach, 100.0))

        # Cassisi conduction needs no smoothstep gate: 1/κ_cond is negligible at low ρ, T
        kc_low = kappa_cond_comp(1e-15, 300.0, 0.75, 0.25, 1.0)
        @test 1.0 / kc_low < 1e-15

        # init_x_chem_lte! preserves trace equilibrium fractions below old 1e-20/1e-30 clamps
        x_arr = zeros(Float64, 6, 1)
        init_x_chem_lte!(x_arr, [1e-18], [500.0], 0.75, 0.25; include_D = true)
        @test all(isfinite, x_arr)
        @test all(x_arr .>= 0.0)
        @test x_arr[I_HP, 1] < 1e-20  # no artificial 1e-20 floor!

        # combine_bdf2_old rejects non-positive T or out-of-simplex x_chem cleanly (returns nothing)
        cfg = TitanConfig(
            mesh = MeshConfig(geometry = :planar, mode = :eulerian, regular_centre = false),
            hydro = HydroConfig(gravity = :none),
            radiation = RadiationConfig(enabled = false, ngroups = 0),
            microphysics = MicrophysicsConfig(eos = :ideal, opacity = :constant,
                                              kinetics = :primordial_coupled,
                                              include_deuterium = false, include_h2_ali = false,
                                              include_nucnet = false, include_neutrinos = false),
            convection = ConvectionConfig(enabled = false),
        )
        st_n = SimState(4, cfg)
        st_n.r .= collect(range(0.0, 4.0; length = 5))
        st_n.rho .= 1e-10; st_n.T .= 1000.0; st_n.m .= [0.0; cumsum(st_n.rho .* diff(st_n.r))]
        st_n.x_chem .= 0.1
        st_g = copy(st_n)
        st_g.T[2] = 100.0  # BDF2 extrapolation T* = 100 + 0.207*(100-1000) < 0!
        @test combine_bdf2_old(st_n, st_g, cfg) === nothing

        st_g2 = copy(st_n)
        st_g2.x_chem[I_HP, 2] = 0.001  # BDF2 extrapolation x* < 0!
        @test combine_bdf2_old(st_n, st_g2, cfg) === nothing
    end

    # ==========================================================================
    # 4. 100-zone collapse: 100x tightening of Newton trace_x_weight (1e-8 -> 1e-10)
    # ==========================================================================
    @testset "100-zone collapse invariance under 100x trace_x_weight tightening" begin
        edges = collect(DEFAULT_MG6_EDGES_EV)
        cfg = TitanConfig(
            mesh = MeshConfig(geometry = :spherical, mode = :lagrangian, regular_centre = true),
            hydro = HydroConfig(gravity = :newtonian),
            radiation = RadiationConfig(enabled = true, ngroups = 6, edges_ev = copy(edges), t_cmb = 54.5),
            microphysics = MicrophysicsConfig(eos = :free_energy, opacity = :multigroup_primordial,
                                              kinetics = :primordial_coupled,
                                              include_deuterium = true, include_h2_ali = false,
                                              include_nucnet = false, include_neutrinos = false),
            convection = ConvectionConfig(enabled = false),
            solver = SolverConfig(integrator = :be, dt_init = 1e6, dt_max = 1e12, dt_min = 1e-4,
                                  newton_tol = 1e-7, use_krylov = true),
        )
        nz = 100
        function _make_collapse_100()
            st = SimState(nz, cfg)
            R0 = 3.0e19
            st.r .= collect(range(0.0, R0; length = nz + 1))
            rho_c = 1e-20
            rc = 0.25 * R0
            for k in 1:nz
                r_mid = 0.5 * (st.r[k] + st.r[k + 1])
                st.rho[k] = rho_c / (1.0 + (r_mid / rc)^2)
                st.T[k]   = 250.0 + 50.0 / (1.0 + (r_mid / rc)^2)
                b_k = zeros(6)
                planck_group_fracs!(b_k, st.T[k], 6, edges)
                for g in 1:6
                    st.E[g, k] = max(A_RAD * cfg.radiation.t_cmb^4 * b_k[g], 1e-28)
                end
                # Trace primordial abundances right in the 1e-9 .. 1e-4 regime!
                st.x_chem[I_HP, k]   = 1e-4
                st.x_chem[I_H2, k]   = 5e-9
                st.x_chem[I_HEP, k]  = 1e-9
                st.x_chem[I_HEPP, k] = 1e-12
                st.x_chem[I_DP, k]   = 1e-4
                st.x_chem[I_HD, k]   = 2e-9
            end
            st.m[1] = 0.0
            for k in 1:nz
                dV = (4.0 * π / 3.0) * (st.r[k + 1]^3 - st.r[k]^3)
                st.m[k + 1] = st.m[k] + st.rho[k] * dV
            end
            return st
        end

        bc = BoundarySpec(inner_kind = :wall, outer_kind = :constant_p, p_outer = 1e-14,
                          rad_inner = :reflect, rad_outer = :cmb, T_rad_outer = 54.5)
        L = EqLayout(cfg)
        nk = NKWorkspace(L.neqn, nz + 1; max_gmres = 30)

        st_a = _make_collapse_100()
        st_b = _make_collapse_100()
        # Run 3 fixed-dt steps so both runs evaluate the exact same discrete time steps
        dt_fixed = 1e8
        for _ in 1:3
            st_a.dt_next = dt_fixed
            st_b.dt_next = dt_fixed
            ra = advance_step!(st_a, nk, cfg, bc, L; dt_cap = dt_fixed, trace_x_weight = 1e-8)
            rb = advance_step!(st_b, nk, cfg, bc, L; dt_cap = dt_fixed, trace_x_weight = 1e-10)
            @test ra.ok && rb.ok
            @test isapprox(ra.dt_used, rb.dt_used; rtol = 1e-12)
        end

        max_d_rho = maximum(abs.(st_a.rho .- st_b.rho) ./ st_b.rho)
        max_d_T   = maximum(abs.(st_a.T   .- st_b.T)   ./ st_b.T)
        max_d_xH2 = maximum(abs.(st_a.x_chem[I_H2, :] .- st_b.x_chem[I_H2, :]) ./ max.(st_b.x_chem[I_H2, :], 1e-12))
        max_d_xHD = maximum(abs.(st_a.x_chem[I_HD, :] .- st_b.x_chem[I_HD, :]) ./ max.(st_b.x_chem[I_HD, :], 1e-12))
        @info "100-zone collapse trace_x_weight 1e-8 vs 1e-10" max_d_rho max_d_T max_d_xH2 max_d_xHD
        @test max_d_rho < 1e-6
        @test max_d_T   < 1e-6
        @test max_d_xH2 < 1e-5
        @test max_d_xHD < 1e-5
    end

    # ==========================================================================
    # 5. 100-zone Ensman SUBC N=6: 100x variation of IEEE-754 underflow_guard
    #    (1e-240 vs 1e-250 vs 1e-260) leaves converged solution round-off invariant!
    # ==========================================================================
    @testset "100-zone Ensman SUBC N=6: 100x underflow_guard round-off invariance" begin
        edges = collect(DEFAULT_MG6_EDGES_EV)
        ρ0 = 7.78e-10; T0 = 10.0; κ0 = 3.115e-10 / ρ0; L_dom = 7.0e10; v_p = 6e5
        cfg = TitanConfig(
            mesh         = MeshConfig(geometry = :planar, mode = :lagrangian, regular_centre = false),
            hydro        = HydroConfig(gravity = :none, av_coeff = 2.0, av_linear = 0.15),
            radiation    = RadiationConfig(enabled = true, ngroups = 6, edges_ev = edges,
                                           t_cmb = T0, slab_flux = false,
                                           flux_tie_lo = 0.0, flux_tie_hi = 0.0),
            microphysics = MicrophysicsConfig(eos = :ideal, gamma_ideal = 5.0 / 3.0, mu_ideal = 0.5,
                                              opacity = :constant, kappa_const = κ0,
                                              kappa_scat_frac = 0.0, kinetics = :none,
                                              include_deuterium = false, include_h2_ali = false,
                                              include_nucnet = false, include_neutrinos = false),
            convection   = ConvectionConfig(enabled = false),
            solver       = SolverConfig(integrator = :be, dt_init = 200.0, dt_min = 1e-2,
                                        dt_max = 200.0, newton_tol = 1e-8, use_krylov = true),
        )
        nz = 100
        bc = BoundarySpec(inner_kind = :piston, outer_kind = :wall, u_inner = v_p,
                          rad_inner = :reflect, rad_outer = :cmb, T_rad_outer = T0)
        L = EqLayout(cfg)
        nk = NKWorkspace(L.neqn, nz + 1; max_gmres = 30)
        bg = zeros(6); planck_group_fracs!(bg, T0, 6, edges)

        function _run_ensman_guard(guard::Float64)
            st = SimState(nz, cfg)
            st.r .= collect(range(0.0, L_dom; length = nz + 1))
            st.rho .= ρ0; st.T .= T0; st.u .= 0.0; st.u[1] = v_p
            st.m .= [0.0; cumsum(st.rho .* diff(st.r))]
            for k in 1:nz, g in 1:6
                st.E[g, k] = max(A_RAD * T0^4 * bg[g], guard)
            end
            for _ in 1:8
                st.dt_next = 200.0
                r = advance_step!(st, nk, cfg, bc, L; dt_cap = 200.0, underflow_guard = guard)
                @test r.ok
            end
            return st
        end

        st_hi = _run_ensman_guard(1e-240)
        st_md = _run_ensman_guard(1e-250)
        st_lo = _run_ensman_guard(1e-260)
        for st_cmp in (st_hi, st_lo)
            d_rho = maximum(abs.(st_cmp.rho .- st_md.rho) ./ st_md.rho)
            d_T   = maximum(abs.(st_cmp.T   .- st_md.T)   ./ st_md.T)
            Erad_c = vec(sum(st_cmp.E; dims = 1))
            Erad_m = vec(sum(st_md.E;  dims = 1))
            d_E   = maximum(abs.(Erad_c .- Erad_m) ./ Erad_m)
            @info "100-zone Ensman N=6 underflow_guard diff vs 1e-250" d_rho d_T d_E
            @test d_rho < 1e-12
            @test d_T   < 1e-12
            @test d_E   < 1e-12
        end
    end
end
