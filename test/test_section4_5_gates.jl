using Test
using LinearAlgebra
using ForwardDiff
using Titan
using Titan.Constants
using Titan.Config
using Titan.State
using Titan.IO
using Titan.FreeEnergyEOS
using Titan.LteCache
using Titan.NucNet
using Titan.MultigroupRad
using Titan.TDC
using Titan.LinearResponse
using Titan.Residuals
using Titan.EnergyLedger
using Titan.NewtonKrylov
using Titan.Trbdf2

@testset "Sections 4 & 5: TDC/Blob Thermo Consistency, Multigroup Rosseland, TR-BDF2 & TOV Ledger, 20-Step Restart" begin

    # ==========================================================================
    # 1. _zone_conv_thermo Exact Consistency with Unified eos_lte_nuc (Multi-Stage Metals + Pairs)
    # ==========================================================================
    @testset "1. _zone_conv_thermo exact match with eos_lte_nuc & nkcheck plateau" begin
        cfg = TitanConfig(
            mesh = MeshConfig(geometry = :spherical, mode = :lagrangian, regular_centre = true),
            hydro = HydroConfig(gravity = :newtonian),
            radiation = RadiationConfig(enabled = true, ngroups = 1, edges_ev = Float64[]),
            microphysics = MicrophysicsConfig(eos = :free_energy, opacity = :high_t,
                                              kinetics = :none, include_deuterium = false,
                                              include_h2_ali = false, include_nucnet = true,
                                              include_neutrinos = true),
            convection = ConvectionConfig(enabled = true, alpha_mlt = 1.5),
        )
        # Cross-branch exact consistency: _zone_conv_thermo == thermo_from_up(eval_eos) for EVERY EOS branch!
        cfg_id = TitanConfig(
            microphysics = MicrophysicsConfig(eos = :ideal, gamma_ideal = 5.0 / 3.0, mu_ideal = 0.6,
                                              kinetics = :none, include_deuterium = false,
                                              include_h2_ali = false, include_nucnet = false,
                                              include_neutrinos = false),
            convection = ConvectionConfig(enabled = true, alpha_mlt = 1.5, fb_eps = 0.0),
        )
        let (ρ, T) = (1e-4, 2e5)
            Γ1, δ, cP, P_tot, _ = Residuals._zone_conv_thermo(ρ, T, cfg_id, nothing, nothing, true)
            th_ref = thermo_from_up((r, t) -> begin p, u, _ = eval_eos(r, t, cfg_id); (u, p) end, ρ, T; radiation = true)
            @test isapprox(P_tot, th_ref.P;  rtol = 1e-13)
            @test isapprox(Γ1,    th_ref.Γ1; rtol = 1e-12)
            @test isapprox(δ,     th_ref.δ;  rtol = 1e-12)
            @test isapprox(cP,    th_ref.cP; rtol = 1e-12)
        end
        cfg_lte = TitanConfig(
            microphysics = MicrophysicsConfig(eos = :free_energy, opacity = :stellar_z0,
                                              kinetics = :lte, include_deuterium = false,
                                              include_h2_ali = false, include_nucnet = false,
                                              include_neutrinos = false),
            convection = ConvectionConfig(enabled = true, alpha_mlt = 1.5, fb_eps = 0.0),
        )
        tab0 = get_lte_table(0.75, 0.25, 0.0)
        # Table interior (1e4 K), C² transition window (10^6.45 K), and full-ion continuation (2e7 K)
        for (ρ, T) in ((1e-6, 1.0e4), (1e-2, 10.0^6.45), (1.0, 2.0e7))
            Γ1, δ, cP, P_tot, _ = Residuals._zone_conv_thermo(ρ, T, cfg_lte, nothing, tab0, true)
            th_ref = thermo_from_up((r, t) -> begin p, u, _ = eval_eos(r, t, cfg_lte; lte_tab = tab0); (u, p) end,
                                    ρ, T; radiation = true)
            @test isapprox(P_tot, th_ref.P;  rtol = 1e-12)
            @test isapprox(Γ1,    th_ref.Γ1; rtol = 1e-11)
            @test isapprox(δ,     th_ref.δ;  rtol = 1e-11)
            @test isapprox(cP,    th_ref.cP; rtol = 1e-11)
        end
        Y_co = co_core_composition(X_c12 = 0.2, X_o16 = 0.8)
        for (ρ, T) in ((1.0e-4, 1.5e5), (1.0e4, 1.5e9), (1.0e6, 3.0e9), (1.0e2, 2.0e8))
            Γ1, δ, cP, P_tot, cs = Residuals._zone_conv_thermo(ρ, T, cfg, Y_co, nothing, true)
            th_ref = thermo_from_up((r, t) -> begin p, u, _ = eval_eos(r, t, cfg; Y_nuc = Y_co); (u, p) end,
                                    ρ, T; radiation = true)
            @test isapprox(P_tot, th_ref.P;  rtol = 1e-11)
            @test isapprox(Γ1,    th_ref.Γ1; rtol = 1e-10)
            @test isapprox(δ,     th_ref.δ;  rtol = 1e-10)
            @test isapprox(cP,    th_ref.cP; rtol = 1e-10)
        end

        # Verify nkcheck (incl. AD repeatability & two-decade plateau) on a C/O core with TDC + NucNet!
        nz = 10
        st = SimState(nz, cfg; nnuc = NucNet.NS)
        st.r .= collect(range(0.0, 5.0e9; length = nz + 1))
        for k in 1:nz
            f = (k - 0.5) / nz
            st.rho[k] = 5.0e5 * exp(-1.5 * f)
            st.T[k]   = 1.8e9 * exp(-0.4 * f)
            st.E[1, k] = A_RAD * st.T[k]^4
            st.Y_nuc[:, k] .= Y_co
        end
        st.m[1] = 0.0
        for k in 1:nz
            st.m[k + 1] = st.m[k] + st.rho[k] * (4.0 * π / 3.0) * (st.r[k + 1]^3 - st.r[k]^3)
        end
        st.w[2:nz] .= 1.0e6
        bc = BoundarySpec(inner_kind = :wall, outer_kind = :constant_p, p_outer = 1.0e22,
                          rad_inner = :reflect, rad_outer = :vacuum)
        old = build_old_stage(st, cfg)
        chk = nkcheck(st, old, cfg, bc, 0.1, 1.0)
        @info "C/O core + TDC + NucNet nkcheck" chk.max_rel_err chk.ad_repeat_err chk.two_dec_err chk.plateau_ok
        @test chk.ad_repeat_err == 0.0
        @test chk.max_rel_err < 1e-6
        @test chk.plateau_ok
    end

    # ==========================================================================
    # 2. Exact Multigroup Rosseland Weights (planck_dB_group_fracs!) & LinearResponse arbitrary m_resp
    # ==========================================================================
    @testset "2. planck_dB_group_fracs! exactness & LinearResponse arbitrary m_resp" begin
        edges = collect(DEFAULT_MG6_EDGES_EV)
        w = zeros(6)
        for Tgas in (300.0, 3000.0, 1.5e4, 1.0e5, 1.0e6)
            planck_dB_group_fracs!(w, Tgas, 6, edges)
            @test isapprox(sum(w), 1.0; atol = 1e-13)
            @test all(>=(0.0), w)
            # Compare against ForwardDiff derivative: w_g == (1/(4 a T³)) d(a T⁴ b_g)/dT
            for g in 1:6
                dEg_dT = ForwardDiff.derivative(T -> begin
                    b = Vector{typeof(T)}(undef, 6)
                    planck_group_fracs!(b, T, 6, edges)
                    A_RAD * T^4 * b[g]
                end, Tgas)
                w_ref = dEg_dT / (4.0 * A_RAD * Tgas^3)
                @test isapprox(w[g], w_ref; atol = 1e-12, rtol = 1e-10)
            end
        end
        w1 = zeros(1)
        planck_dB_group_fracs!(w1, 1.0e4, 1, Float64[])
        @test w1[1] == 1.0

        # Arbitrary responding species count in LinearResponse (ns = 3 -> m_resp = 5, non-hardcoded!)
        f3(z) = [z[1] * z[2] * (1.0 + z[3] + z[4] + z[5]),
                 1.5 * z[2] + 10.0 * z[3] + 5.0 * z[4] + 2.0 * z[5],
                 -(z[3] - 0.2), -(z[4] - 0.1), -(z[5] - 0.05)]
        d3 = lresp_eval_lifted(f3, [1.0, 100.0, 0.2, 0.1, 0.05, 0.0], 3)
        th_eq = lresp(d3, 1e-6; include_rad = false)
        th_fr = lresp_frozen(d3; include_rad = false)
        @test isfinite(th_eq.gam1) && isfinite(th_fr.gam1)
    end

    # ==========================================================================
    # 3. 100-Zone s5_zams15 fb_eps Convergence Study (1e-4, 1e-6, 1e-8, 0.0)
    # ==========================================================================
    @testset "3. 100-zone s5_zams15 TDC fb_eps convergence (1e-4, 1e-6, 1e-8, 0.0)" begin
        # Exact Lane-Emden n=3 hydrostatic 15 M☉ Pop III ZAMS polytrope (100 zones)
        function _make_zams15_100(cfg::TitanConfig; nz::Int = 100)
            n_poly = 3.0; M_tot = 15.0 * M_SUN; R_star = 1.55 * R_SUN
            dξ = 0.002; ξs = Float64[0.0]; θs = Float64[1.0]; ϕs = Float64[0.0]
            ξ = 0.0; θ = 1.0; ϕ = 0.0
            for _ in 1:20000
                f2(x, t, p) = x < 1e-12 ? -1.0 / 3.0 : -(2.0 / x) * p - max(t, 0.0)^n_poly
                k1t = ϕ; k1p = f2(ξ, θ, ϕ)
                k2t = ϕ + 0.5dξ*k1p; k2p = f2(ξ + 0.5dξ, θ + 0.5dξ*k1t, k2t)
                k3t = ϕ + 0.5dξ*k2p; k3p = f2(ξ + 0.5dξ, θ + 0.5dξ*k2t, k3t)
                k4t = ϕ + dξ*k3p;    k4p = f2(ξ + dξ, θ + dξ*k3t, k4t)
                θn = θ + (dξ / 6.0) * (k1t + 2k2t + 2k3t + k4t)
                ϕn = ϕ + (dξ / 6.0) * (k1p + 2k2p + 2k3p + k4p)
                ξ += dξ
                if θn <= 0.0
                    frac = θ / (θ - θn); ξ = ξ - dξ + frac * dξ
                    push!(ξs, ξ); push!(θs, 0.0); push!(ϕs, ϕ + frac * (ϕn - ϕ)); break
                end
                θ = θn; ϕ = ϕn; push!(ξs, ξ); push!(θs, θ); push!(ϕs, ϕ)
            end
            ξ1 = ξs[end]; dθ1 = abs(ϕs[end]); α = R_star / ξ1
            ρ_c = M_tot / (4.0 * π * α^3 * ξ1^2 * dθ1)
            K_p = 4.0 * π * G_NEWTON * α^2 / ((n_poly + 1.0) * ρ_c^(1.0 / n_poly - 1.0))
            st = SimState(nz, cfg)
            st.r .= collect(range(0.0, 0.96 * R_star; length = nz + 1))
            lte_tab = get_lte_table(0.75, 0.25, 0.0)
            for k in 1:nz
                rc = 0.5 * (st.r[k] + st.r[k + 1]); ξc = rc / α
                idx = clamp(searchsortedlast(ξs, ξc), 1, length(ξs) - 1)
                frac = (ξc - ξs[idx]) / max(ξs[idx + 1] - ξs[idx], 1e-30)
                θc = max((1.0 - frac) * θs[idx] + frac * θs[idx + 1], 1e-4)
                ρk = ρ_c * θc^n_poly; Pk = K_p * ρk^(1.0 + 1.0 / n_poly)
                st.rho[k] = ρk
                loT = 1e3; hiT = 3e10
                for _ in 1:60
                    mid = sqrt(loT * hiT)
                    pg, _, _ = eval_eos(ρk, mid, cfg; lte_tab)
                    (pg + A_RAD * mid^4 / 3.0 < Pk) ? (loT = mid) : (hiT = mid)
                end
                st.T[k] = sqrt(loT * hiT)
            end
            # Superadiabatic core onset (exact marginal w = 0 initial condition!)
            for k in 1:25
                st.T[k] *= 1.0 + 0.30 * (26 - k) / 25.0
            end
            for k in 1:nz
                st.E[1, k] = A_RAD * st.T[k]^4
            end
            st.m[1] = 0.0
            for k in 1:nz
                st.m[k + 1] = st.m[k] + st.rho[k] * (4.0 * π / 3.0) * (st.r[k + 1]^3 - st.r[k]^3)
            end
            fill!(st.w, 0.0)
            p_out, _, _ = eval_eos(st.rho[nz], st.T[nz], cfg; lte_tab)
            return st, p_out
        end

        function _zams_cfg(eps_val::Float64)
            return TitanConfig(
                mesh = MeshConfig(geometry = :spherical, mode = :lagrangian, regular_centre = true),
                hydro = HydroConfig(gravity = :newtonian),
                radiation = RadiationConfig(enabled = true, ngroups = 1, edges_ev = Float64[]),
                microphysics = MicrophysicsConfig(eos = :free_energy, opacity = :stellar_z0,
                                                  kinetics = :lte, include_deuterium = false,
                                                  include_h2_ali = false, include_nucnet = false,
                                                  include_neutrinos = false),
                convection = ConvectionConfig(enabled = true, alpha_mlt = 1.5, alpha_t = 0.01, fb_eps = eps_val),
                solver = SolverConfig(integrator = :be, theta_be = 1.0, dt_init = 100.0, dt_min = 1e-2,
                                      dt_max = 100.0, newton_tol = 1e-7, newton_max_iter = 25, max_retries = 8),
            )
        end

        # FIXED-dt run: all eps are compared at the SAME physical time with the SAME step sequence
        # (an adaptive/retrying driver would compare different times: the exact-FB Newton iteration
        # from the cold w = 0 start can reject dt = 100 and retry at 50, see the @test_broken below).
        function _run_zams_fbeps(eps_val::Float64; nz::Int = 100, nsteps::Int = 8, dt::Float64 = 25.0)
            cfg = _zams_cfg(eps_val)
            st, p_out = _make_zams15_100(cfg; nz = nz)
            bc = BoundarySpec(inner_kind = :wall, outer_kind = :free, p_outer = p_out,
                              rad_inner = :reflect, rad_outer = :cmb, T_rad_outer = st.T[end])
            L = EqLayout(cfg)
            nk = NKWorkspace(L.neqn, nz + 1; max_gmres = 30)
            n_ok = 0; nit = 0
            for _ in 1:nsteps
                st.dt_next = dt
                r = advance_step!(st, nk, cfg, bc, L; dt_cap = dt)
                r.ok && (n_ok += 1); nit += r.niters
            end
            return (n_ok = n_ok, nit = nit, time = st.time, nrej = st.ctrl.n_reject_newton,
                    Tc = st.T[1], R = st.r[end], wmax = maximum(st.w), nconv = count(>(1.0), st.w),
                    T = copy(st.T))
        end

        eps_list = (1e-4, 1e-6, 1e-8, 1e-10)
        rs = Dict(e => _run_zams_fbeps(e) for e in eps_list)
        r0 = _run_zams_fbeps(0.0)
        dTmax(r) = maximum(abs.(r.T ./ r0.T .- 1.0))
        errs = [dTmax(rs[e]) for e in eps_list]
        @info "100-zone ZAMS15 fb_eps sweep (fixed dt = 25 s, 8 steps): max|T/T0 - 1| vs exact eps = 0" eps_list errs r0
        @test all(rs[e].n_ok == 8 && rs[e].nrej == 0 for e in eps_list) && r0.n_ok == 8 && r0.nrej == 0
        @test all(rs[e].time == r0.time for e in eps_list)
        @test r0.nconv >= 10 && r0.wmax > 1e3          # active convective core (15 interfaces w > 1 cm/s)
        # eps -> 0 converges to the exact-FB discrete solution (measured: 3.6e-5, 1.5e-8, 1e-10 = Newton floor)
        @test errs[1] < 1e-4
        @test errs[2] < 1e-7
        @test errs[3] < 1e-9 && errs[4] < 1e-9
        @test errs[2] < 1e-2 * errs[1]                 # order >= 1 per decade pair (measured ~1.7)
        @test isapprox(rs[1e-8].Tc, r0.Tc; rtol = 1e-9) && isapprox(rs[1e-8].R, r0.R; rtol = 1e-10)

        # The eps = 1e-10 solution at dt = 100 s (cold w = 0 start) is a solution of the EXACT (eps = 0) problem:
        # one exact-FB Newton iteration leaves it unchanged.
        cfgs = _zams_cfg(1e-10)
        st, p_out = _make_zams15_100(cfgs)
        bc = BoundarySpec(inner_kind = :wall, outer_kind = :free, p_outer = p_out,
                          rad_inner = :reflect, rad_outer = :cmb, T_rad_outer = st.T[end])
        L = EqLayout(cfgs); nk = NKWorkspace(L.neqn, st.nz + 1; max_gmres = 30)
        old = build_old_stage(st, cfgs)
        rs_ = newton_solve!(st, old, nk, cfgs, bc, L, 100.0, 1.0)
        @test rs_.converged
        T_s = copy(st.T); w_s = copy(st.w)
        rp = newton_solve!(st, old, nk, _zams_cfg(0.0), bc, L, 100.0, 1.0)
        @test rp.converged && rp.niters <= 2
        @test maximum(abs.(st.T ./ T_s .- 1.0)) < 1e-10
        @test maximum(abs.(st.w .- w_s)) < 1e-6          # cm/s, vs wmax ~ 3e5

        # Exact-FB (fb_eps = 0.0) cold w = 0 start at dt = 100 s: the convective core SWITCHES ON (w = 0 -> w > 0 in 16
        # zones, the iterate leaves the active corner (w = 0, F >= 0) as F turns negative).  Plain semismooth Newton
        # (no smoothing, no fallback) lands on the same discrete solution as the eps = 1e-10 -> exact reference.
        cfg00 = _zams_cfg(0.0)
        stc = _make_zams15_100(cfg00)[1]
        @test all(==(0.0), stc.w)
        oldc = build_old_stage(stc, cfg00)
        rc0 = newton_solve!(stc, oldc, nk, cfg00, bc, L, 100.0, 1.0)
        @test rc0.converged
        @test count(>(1.0), stc.w) >= 10                 # switched on (measured 16)
        @test maximum(abs.(stc.T ./ T_s .- 1.0)) < 1e-10
        @test maximum(abs.(stc.w .- w_s)) < 1e-6
        @test rc0.niters <= 12                           # measured 9 (15 before the FB-row merit scale)

        # Same cold start with cq2 = 0.  The iterates differ (AV acts once u != 0), the problem has the same structure:
        # before the FB-row merit scale + Cauchy step this stalled in the line search (trueres 6.7e-4, node 17 held at
        # w = 0 with F = +1.8 cm/s while the solution has w_17 = 5.0e3 cm/s; DESIGN fbglob).  Reference: eps = 1e-10 -> exact.
        cfgn = TitanConfig(mesh = cfg00.mesh, hydro = HydroConfig(gravity = :newtonian, cq2 = 0.0),
                           radiation = cfg00.radiation, microphysics = cfg00.microphysics,
                           convection = cfg00.convection, solver = cfg00.solver)
        cfgne = TitanConfig(mesh = cfg00.mesh, hydro = HydroConfig(gravity = :newtonian, cq2 = 0.0),
                            radiation = cfg00.radiation, microphysics = cfg00.microphysics,
                            convection = ConvectionConfig(enabled = true, alpha_mlt = 1.5, alpha_t = 0.01, fb_eps = 1e-10),
                            solver = cfg00.solver)
        stn = _make_zams15_100(cfgn)[1]
        oldn = build_old_stage(stn, cfgn)
        stne = copy(stn)
        @test newton_solve!(stne, oldn, nk, cfgne, bc, L, 100.0, 1.0).converged
        @test newton_solve!(stne, oldn, nk, cfgn, bc, L, 100.0, 1.0).converged
        rn = newton_solve!(stn, oldn, nk, cfgn, bc, L, 100.0, 1.0)
        @info "exact-FB cold start, cq2 = 0: niters=$(rn.niters) trueres=$(rn.trueres) w17=$(stn.w[17])"
        @test rn.converged && rn.niters <= 12            # measured 9
        @test count(>(1.0), stn.w) >= 10
        @test maximum(abs.(stn.T ./ stne.T .- 1.0)) < 1e-10
        @test maximum(abs.(stn.w .- stne.w)) < 1e-6

        # A convective zone SHUTS OFF during the step: w = 1e3 cm/s (old state) in the 83 stable zones relaxes to
        # w = 0 (F(w = 0) >= 0: the active corner is reached and kept), the core stays convective.  No fallback.
        s_off = copy(stc)
        zoff = [j for j in 2:s_off.nz if s_off.w[j] < 1e-30]
        @test length(zoff) >= 50
        for j in zoff; s_off.w[j] = 1.0e3; end
        old_off = build_old_stage(s_off, cfg00)
        r_off = newton_solve!(s_off, old_off, nk, cfg00, bc, L, 100.0, 1.0)
        @test r_off.converged
        @test maximum(abs.(s_off.w[zoff])) < 1e-12        # on the corner to solver precision (measured |w| <= 7e-25 cm/s, vs 1e3 before)
        @test minimum(s_off.w) > -1e-12                   # FB root has w >= 0; iterates carry O(1e-25) round-off only
        @test count(>(1.0), s_off.w) >= 10                # the active core persists
    end

    # ==========================================================================
    # 4. Stronger §5 Gates: Full 2-Stage TR-BDF2 & :tov_1pn Energy Ledger
    # ==========================================================================
    @testset "4. Exact 2-stage TR-BDF2 & :tov_1pn EnergyLedger conservation" begin
        for grav in (:newtonian, :tov_1pn)
            cfg = TitanConfig(
                mesh = MeshConfig(geometry = :spherical, mode = :lagrangian, regular_centre = true),
                hydro = HydroConfig(gravity = grav),
                radiation = RadiationConfig(enabled = true, ngroups = 1, edges_ev = Float64[]),
                microphysics = MicrophysicsConfig(eos = :ideal, gamma_ideal = 5.0 / 3.0, mu_ideal = 0.6,
                                                  opacity = :constant, kappa_const = 0.4,
                                                  kinetics = :none, include_deuterium = false,
                                                  include_h2_ali = false, include_nucnet = false,
                                                  include_neutrinos = false),
                convection = ConvectionConfig(enabled = false),
                solver = SolverConfig(integrator = :trbdf2, dt_init = 1.0, dt_min = 1e-4, dt_max = 10.0,
                                      newton_tol = 1e-10, dterr_rtol = 0.5, use_krylov = true),
            )
            nz = 20
            st = SimState(nz, cfg)
            R0 = 1.0e13 # compact massive SMS-like sphere: 2Gm/(rc²) ~ 1e-2 (strong 1PN!)
            st.r .= collect(range(0.0, R0; length = nz + 1))
            for k in 1:nz
                f = (k - 0.5) / nz
                st.rho[k] = 1.0e-2 * (1.0 - 0.5 * f)
                st.T[k]   = 2.0e7 * (1.0 - 0.3 * f)
                st.E[1, k] = A_RAD * st.T[k]^4
            end
            st.m[1] = 0.0
            for k in 1:nz
                st.m[k + 1] = st.m[k] + st.rho[k] * (4.0 * π / 3.0) * (st.r[k + 1]^3 - st.r[k]^3)
            end
            # Give moderate inward velocity so gravitational & 1PN work is active on step 1
            for j in 2:(nz + 1)
                st.u[j] = -1.0e7 * (st.r[j] / R0)
            end
            p_out, _, _ = eval_eos(st.rho[nz], st.T[nz], cfg)
            bc = BoundarySpec(inner_kind = :wall, outer_kind = :constant_p, p_outer = p_out,
                              rad_inner = :reflect, rad_outer = :cmb, T_rad_outer = st.T[nz])
            L = EqLayout(cfg)
            nk = NKWorkspace(L.neqn, nz + 1; max_gmres = 30)
            st_g = copy(st)
            st_n = copy(st)
            res = advance_step!(st, nk, cfg, bc, L; st_g_out = st_g)
            @test res.ok && res.mode == :trbdf2
            rep = check_trbdf2_energy(st_n, st_g, st, cfg, bc, res.dt_used)
            @info "TR-BDF2 EnergyLedger" grav rep.rel_imbalance rep.dE_tot rep.flux_work rep.src_net
            @test rep.rel_imbalance < 1e-7
        end
    end

    # ==========================================================================
    # 5. 20-Step Bit-Identical HDF5 Restart with Evolving Composition (x_chem & Y_nuc)
    # ==========================================================================
    @testset "5. 20-step bit-identical HDF5 restart with evolving x_chem and Y_nuc" begin
        # 5a. Evolving primordial chemistry x_chem (10 steps -> checkpoint -> 10 more steps == 20 straight!)
        edges = collect(DEFAULT_MG6_EDGES_EV)
        cfg_c = TitanConfig(
            mesh = MeshConfig(geometry = :planar, mode = :lagrangian, regular_centre = false),
            hydro = HydroConfig(gravity = :none),
            radiation = RadiationConfig(enabled = true, ngroups = 6, edges_ev = copy(edges), t_cmb = 5000.0),
            microphysics = MicrophysicsConfig(eos = :free_energy, opacity = :multigroup_primordial,
                                              kinetics = :primordial_coupled,
                                              include_deuterium = true, include_h2_ali = false,
                                              include_nucnet = false, include_neutrinos = false),
            convection = ConvectionConfig(enabled = false),
            solver = SolverConfig(integrator = :trbdf2, dt_init = 1e2, dt_max = 1e6, dt_min = 1e-6,
                                  newton_tol = 1e-7, use_krylov = true),
        )
        nz = 8
        st1 = SimState(nz, cfg_c)
        st1.r .= collect(range(0.0, 1.0e12; length = nz + 1))
        st1.rho .= 1e-10; st1.T .= 6000.0
        st1.m .= [0.0; cumsum(st1.rho .* diff(st1.r))]
        b = zeros(6); planck_group_fracs!(b, 6000.0, 6, edges)
        for k in 1:nz, g in 1:6
            st1.E[g, k] = max(A_RAD * 6000.0^4 * b[g], 1e-30)
        end
        st1.x_chem[Titan.PrimordialNet.I_HP, :]   .= 0.05
        st1.x_chem[Titan.PrimordialNet.I_H2, :]   .= 0.02
        st1.x_chem[Titan.PrimordialNet.I_HEP, :]  .= 1e-3
        st1.x_chem[Titan.PrimordialNet.I_HEPP, :] .= 1e-6
        st1.x_chem[Titan.PrimordialNet.I_DP, :]   .= 0.05
        st1.x_chem[Titan.PrimordialNet.I_HD, :]   .= 0.01
        bc_c = BoundarySpec(inner_kind = :wall, outer_kind = :wall, rad_inner = :reflect, rad_outer = :reflect)
        Lc = EqLayout(cfg_c)
        nk1 = NKWorkspace(Lc.neqn, nz + 1; max_gmres = 30)
        x_init = copy(st1.x_chem)

        for _ in 1:10
            r = advance_step!(st1, nk1, cfg_c, bc_c, Lc)
            @test r.ok
        end
        # Checkpoint at step 10 and load into fresh state + fresh NKWorkspace
        st2, cfg2 = mktempdir() do dir
            p = joinpath(dir, "ck10_chem.h5")
            save_checkpoint(p, st1, cfg_c)
            load_checkpoint(p)
        end
        @test isequal(st1, st2) && cfg2 == cfg_c
        nk2 = NKWorkspace(Lc.neqn, nz + 1; max_gmres = 30)
        for _ in 1:10
            r1 = advance_step!(st1, nk1, cfg_c, bc_c, Lc)
            r2 = advance_step!(st2, nk2, cfg2,  bc_c, Lc)
            @test r1.ok && r2.ok
        end
        @test maximum(abs.(st1.x_chem .- x_init)) > 1e-4  # composition genuinely evolved!
        @test isequal(st1, st2)                           # bit-identical across 20 steps!

        # 5b. Evolving nuclear composition Y_nuc (10 steps -> checkpoint -> 10 more steps == 20 straight!)
        cfg_n = TitanConfig(
            mesh = MeshConfig(geometry = :spherical, mode = :lagrangian, regular_centre = true),
            hydro = HydroConfig(gravity = :newtonian),
            radiation = RadiationConfig(enabled = true, ngroups = 1, edges_ev = Float64[]),
            microphysics = MicrophysicsConfig(eos = :free_energy, opacity = :high_t,
                                              kinetics = :none, include_deuterium = false,
                                              include_h2_ali = false, include_nucnet = true,
                                              include_neutrinos = true),
            convection = ConvectionConfig(enabled = false),
            solver = SolverConfig(integrator = :trbdf2, dt_init = 1e-2, dt_max = 1.0, dt_min = 1e-8,
                                  newton_tol = 1e-7, use_krylov = true),
        )
        Y_co = co_core_composition(X_c12 = 0.2, X_o16 = 0.8)
        sn1 = SimState(nz, cfg_n; nnuc = NucNet.NS)
        sn1.r .= collect(range(0.0, 4.0e9; length = nz + 1))
        for k in 1:nz
            f = (k - 0.5) / nz
            sn1.rho[k] = 8.0e5 * exp(-1.2 * f)
            sn1.T[k]   = 2.6e9 * exp(-0.25 * f)
            sn1.E[1, k] = A_RAD * sn1.T[k]^4
            sn1.Y_nuc[:, k] .= Y_co
        end
        sn1.m[1] = 0.0
        for k in 1:nz
            sn1.m[k + 1] = sn1.m[k] + sn1.rho[k] * (4.0 * π / 3.0) * (sn1.r[k + 1]^3 - sn1.r[k]^3)
        end
        p_out_n, _, _ = eval_eos(sn1.rho[nz], sn1.T[nz], cfg_n; Y_nuc = view(sn1.Y_nuc, :, nz))
        # Radiation outer boundary: CMB-type bath at the outer zone's initial temperature.
        # A vacuum boundary on an optically thick (tau ~ 5e12) 2e9 K zone is a 2e9 K blackbody
        # surface with radiative acceleration ~1e16 g, a transient this test was never meant to
        # exercise (it passed before only via a backward-Euler retry converging at the iteration
        # cap). See v2prod/vef2/5b_diag2.md and v2prod/vef2/bc5b/. The same bc_n is used for the
        # straight and the restarted run below.
        bc_n = BoundarySpec(inner_kind = :wall, outer_kind = :constant_p, p_outer = p_out_n,
                            rad_inner = :reflect, rad_outer = :cmb, T_rad_outer = sn1.T[nz])
        Ln = EqLayout(cfg_n)
        nkn1 = NKWorkspace(Ln.neqn, nz + 1; max_gmres = 30)
        Y_init = copy(sn1.Y_nuc)
        for _ in 1:10
            r = advance_step!(sn1, nkn1, cfg_n, bc_n, Ln)
            @test r.ok
        end
        sn2, cfgn2 = mktempdir() do dir
            p = joinpath(dir, "ck10_nuc.h5")
            save_checkpoint(p, sn1, cfg_n)
            load_checkpoint(p)
        end
        @test isequal(sn1, sn2) && cfgn2 == cfg_n
        nkn2 = NKWorkspace(Ln.neqn, nz + 1; max_gmres = 30)
        for _ in 1:10
            r1 = advance_step!(sn1, nkn1, cfg_n, bc_n, Ln)
            r2 = advance_step!(sn2, nkn2, cfgn2, bc_n, Ln)
            @test r1.ok && r2.ok
        end
        @test maximum(abs.(sn1.Y_nuc .- Y_init)) > 1e-6  # nuclear composition genuinely burned!
        @test isequal(sn1, sn2)                          # bit-identical across 20 steps!
    end
end
