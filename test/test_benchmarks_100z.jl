using Test
using LinearAlgebra
using ForwardDiff
using Titan
using Titan.Constants
using Titan.Config
using Titan.State
using Titan.FreeEnergyEOS
using Titan.LteCache
using Titan.NucNet
using Titan.Neutrinos
using Titan.MeshMotion
using Titan.MultigroupRad
using Titan.PrimordialNet
using Titan.Residuals
using Titan.EnergyLedger
using Titan.NewtonKrylov
using Titan.Trbdf2
using Titan.Driver

include(joinpath(@__DIR__, "..", "benchmarks", "abn02_popiii.jl"))

# Self-contained exact 1D Sod Riemann solver (Toro 2009) for 100-zone verification
function _sod_exact_100z(x::Float64, t::Float64; x0 = 0.5, γ = 1.4,
                         ρL = 1.0, pL = 1.0, ρR = 0.125, pR = 0.1)
    cL = sqrt(γ * pL / ρL)
    cR = sqrt(γ * pR / ρR)
    AL = 2 / ((γ + 1) * ρL); BL = (γ - 1) / (γ + 1) * pL
    AR = 2 / ((γ + 1) * ρR); BR = (γ - 1) / (γ + 1) * pR
    fL(p) = p > pL ? (p - pL) * sqrt(AL / (p + BL)) : (2cL / (γ - 1)) * ((p / pL)^((γ - 1) / (2γ)) - 1)
    fR(p) = p > pR ? (p - pR) * sqrt(AR / (p + BR)) : (2cR / (γ - 1)) * ((p / pR)^((γ - 1) / (2γ)) - 1)
    p = 0.3
    for _ in 1:40
        g(q) = fL(q) + fR(q)
        p -= g(p) / ForwardDiff.derivative(g, p)
    end
    u_star  = 0.5 * (fR(p) - fL(p))
    ρ_starL = ρL * (p / pL)^(1 / γ)
    ρ_starR = ρR * ((p / pR + (γ - 1) / (γ + 1)) / ((γ - 1) / (γ + 1) * p / pR + 1))
    S_shock = cR * sqrt((γ + 1) / (2γ) * p / pR + (γ - 1) / (2γ))
    c_starL = cL * (p / pL)^((γ - 1) / (2γ))
    s = (x - x0) / t
    if s < -cL
        return (ρL, 0.0, pL)
    elseif s < u_star - c_starL
        u = 2 / (γ + 1) * (cL + s)
        c = 2 / (γ + 1) * (cL - 0.5 * (γ - 1) * s)
        return (ρL * (c / cL)^(2 / (γ - 1)), u, pL * (c / cL)^(2γ / (γ - 1)))
    elseif s < u_star
        return (ρ_starL, u_star, p)
    elseif s < S_shock
        return (ρ_starR, u_star, p)
    else
        return (ρR, 0.0, pR)
    end
end

# Self-contained Lane-Emden polytrope builder for 100-zone stellar benchmarks
function _polytrope_100z(nz::Int, M_tot::Float64, R_star::Float64, n_poly::Float64,
                         cfg::TitanConfig; Y_init::Union{Nothing,Vector{Float64}} = nothing)
    dξ = 0.002
    ξs = Float64[0.0]; θs = Float64[1.0]; ϕs = Float64[0.0]
    ξ = 0.0; θ = 1.0; ϕ = 0.0
    for _ in 1:20000
        f2(x, t, p) = x < 1e-12 ? -1.0 / 3.0 : -(2.0 / x) * p - max(t, 0.0)^n_poly
        k1t = ϕ; k1p = f2(ξ, θ, ϕ)
        k2t = ϕ + 0.5dξ * k1p; k2p = f2(ξ + 0.5dξ, θ + 0.5dξ * k1t, ϕ + 0.5dξ * k1p)
        k3t = ϕ + 0.5dξ * k2p; k3p = f2(ξ + 0.5dξ, θ + 0.5dξ * k2t, ϕ + 0.5dξ * k2p)
        k4t = ϕ + dξ * k3p;    k4p = f2(ξ + dξ,    θ + dξ * k3t,    ϕ + dξ * k3p)
        θn = θ + (dξ / 6.0) * (k1t + 2k2t + 2k3t + k4t)
        ϕn = ϕ + (dξ / 6.0) * (k1p + 2k2p + 2k3p + k4p)
        ξ += dξ
        if θn <= 0.0
            frac = θ / (θ - θn)
            ξ = ξ - dξ + frac * dξ
            push!(ξs, ξ); push!(θs, 0.0); push!(ϕs, ϕ + frac * (ϕn - ϕ))
            break
        end
        θ = θn; ϕ = ϕn
        push!(ξs, ξ); push!(θs, θ); push!(ϕs, ϕ)
    end
    ξ1 = ξs[end]; dθ1 = abs(ϕs[end]); α = R_star / ξ1
    ρ_c = M_tot / (4.0 * π * α^3 * ξ1^2 * dθ1)
    K_p = 4.0 * π * G_NEWTON * α^2 / ((n_poly + 1.0) * ρ_c^(1.0 / n_poly - 1.0))

    nn = Y_init === nothing ? 0 : NucNet.NS
    st = SimState(nz, cfg; nnuc = nn)
    st.r .= collect(range(0.0, 0.96 * R_star; length = nz + 1))
    lte_tab = cfg.microphysics.eos == :free_energy && Y_init === nothing ?
        get_lte_table(cfg.microphysics.x_primordial, cfg.microphysics.y_primordial, 0.0) : nothing

    ng = cfg.radiation.ngroups
    bg = zeros(Float64, max(ng, 1))
    p_out = 0.0
    for k in 1:nz
        rc = 0.5 * (st.r[k] + st.r[k + 1])
        ξc = rc / α
        idx = clamp(searchsortedlast(ξs, ξc), 1, length(ξs) - 1)
        frac = (ξc - ξs[idx]) / max(ξs[idx + 1] - ξs[idx], 1e-30)
        θc = max((1.0 - frac) * θs[idx] + frac * θs[idx + 1], 1e-4)
        ρk = ρ_c * θc^n_poly
        Pk = K_p * ρk^(1.0 + 1.0 / n_poly)
        st.rho[k] = ρk
        if Y_init !== nothing
            st.Y_nuc[:, k] .= Y_init
        end
        loT = 1e3; hiT = 3e10
        Yk = Y_init === nothing ? nothing : view(st.Y_nuc, :, k)
        for _ in 1:80
            mid = sqrt(loT * hiT)
            pg, _, _ = eval_eos(ρk, mid, cfg; Y_nuc = Yk, lte_tab)
            pt = pg + A_RAD * mid^4 / 3.0
            if pt < Pk
                loT = mid
            else
                hiT = mid
            end
        end
        st.T[k] = sqrt(loT * hiT)
        if ng > 0
            planck_group_fracs!(bg, st.T[k], ng, cfg.radiation.edges_ev)
            for g in 1:ng
                st.E[g, k] = max(A_RAD * st.T[k]^4 * bg[g], 1e-200)
            end
        end
        st.m[k + 1] = st.m[k] + ρk * zone_volume(st.r[k], st.r[k + 1], true)
        if k == nz
            pg, _, _ = eval_eos(ρk, st.T[k], cfg; Y_nuc = Yk, lte_tab)
            p_out = pg
        end
    end
    return st, p_out
end

@testset "Section 8: 100-Zone Multigroup Benchmarks Suite (PI §0.6 Standard)" begin

    # ==========================================================================
    # 1. 100-Zone Sod Shock Tube (Exact Riemann L1 < 3%, ETOTMON < 1e-11)
    # ==========================================================================
    @testset "8.1 100-Zone Sod Shock Tube" begin
        nz = 100
        γ = 1.4
        μ_unit = K_BOLTZ / M_H
        cfg = TitanConfig(
            mesh         = MeshConfig(geometry = :planar, mode = :lagrangian, regular_centre = false),
            hydro        = HydroConfig(gravity = :none, av_coeff = 2.0, av_linear = 0.15),
            radiation    = RadiationConfig(enabled = false),
            microphysics = MicrophysicsConfig(eos = :ideal, gamma_ideal = γ, mu_ideal = μ_unit,
                                              kinetics = :none, include_deuterium = false,
                                              include_h2_ali = false, include_nucnet = false,
                                              include_neutrinos = false),
            convection   = ConvectionConfig(enabled = false),
            solver       = SolverConfig(integrator = :trbdf2, dt_init = 2e-3, dt_min = 1e-6,
                                        dt_max = 1e-2, t_stop = 0.2, max_steps = 500,
                                        newton_tol = 1e-9, dterr_rtol = 0.02, use_krylov = true),
        )
        st = SimState(nz, cfg)
        st.r .= collect(range(0.0, 1.0; length = nz + 1))
        for k in 1:nz
            xc = 0.5 * (st.r[k] + st.r[k + 1])
            st.rho[k] = xc < 0.5 ? 1.0 : 0.125
            st.T[k]   = (xc < 0.5 ? 1.0 : 0.1) / st.rho[k]
        end
        st.m .= [0.0; cumsum(st.rho .* diff(st.r))]
        bc = BoundarySpec(inner_kind = :wall, outer_kind = :wall)
        E0 = energy_snapshot(st, cfg).E_tot
        reason, _ = run!(st, cfg, bc)
        @test reason == :t_stop
        E1 = energy_snapshot(st, cfg).E_tot
        @test abs(E1 - E0) / E0 < 1e-11
        dx = diff(st.r)
        xc = 0.5 .* (st.r[1:end-1] .+ st.r[2:end])
        rho_ex = [_sod_exact_100z(x, st.time)[1] for x in xc]
        p_ex   = [_sod_exact_100z(x, st.time)[3] for x in xc]
        p_num  = [ideal_eos(st.rho[k], st.T[k], cfg)[1] for k in 1:nz]
        @test sum(abs.(st.rho .- rho_ex) .* dx) / sum(rho_ex .* dx) < 0.03
        @test sum(abs.(p_num .- p_ex) .* dx) / sum(p_ex .* dx) < 0.03
    end

    # ==========================================================================
    # 2. 100-Zone Spherical Noh High-Mach Shock (r_s = |u0| t / 3, ρ = 64 ρ0)
    # ==========================================================================
    @testset "8.2 100-Zone Spherical Noh High-Mach Shock" begin
        nz = 100
        γ = 5.0 / 3.0
        R = 1e10; RIN = 0.01 * R; ρ0 = 1e-10; T0 = 10.0; u0 = -1e6
        tend = 0.6 * R / abs(u0)
        cfg = TitanConfig(
            mesh         = MeshConfig(geometry = :spherical, mode = :eulerian, regular_centre = false),
            hydro        = HydroConfig(gravity = :none, av_coeff = 0.05, av_linear = 0.0),
            radiation    = RadiationConfig(enabled = false),
            microphysics = MicrophysicsConfig(eos = :ideal, gamma_ideal = γ, mu_ideal = 1.0,
                                              kinetics = :none, include_deuterium = false,
                                              include_h2_ali = false, include_nucnet = false,
                                              include_neutrinos = false),
            convection   = ConvectionConfig(enabled = false),
            solver       = SolverConfig(integrator = :trbdf2, dt_init = 0.5,
                                        dt_min = 1e-4, dt_max = 25.0, t_stop = tend,
                                        max_steps = 4000, newton_tol = 1e-6, dterr_rtol = 0.03,
                                        use_krylov = false),
        )
        st = SimState(nz, cfg)
        st.r .= collect(range(RIN, R; length = nz + 1))
        st.rho .= ρ0; st.T .= T0; st.u .= u0; st.u[1] = 0.0; st.m[1] = 0.0
        for k in 1:nz
            st.m[k + 1] = st.m[k] + st.rho[k] * zone_volume(st.r[k], st.r[k + 1], true)
        end
        bc = BoundarySpec(inner_kind = :wall, outer_kind = :inflow,
                          u_outer = u0, rho_outer = ρ0, T_outer = T0)
        reason, _ = run!(st, cfg, bc)
        @test reason == :t_stop
        rs_exact = abs(u0) * st.time / 3.0
        rc = 0.5 .* (st.r[1:end-1] .+ st.r[2:end])
        ish = findlast(>(32.0 * ρ0), st.rho)
        @test ish !== nothing
        @test 0.95 <= rc[ish] / rs_exact <= 1.05
        T_rh = (γ - 1.0) * M_H * 0.5 * u0^2 / K_BOLTZ
        sel = findall(x -> 0.30 * rs_exact < x < 0.85 * rs_exact, rc)
        @test !isempty(sel)
        dV_sel = [zone_volume(st.r[k], st.r[k + 1], true) for k in sel]
        mean_T = sum(st.T[sel] .* dV_sel) / (sum(dV_sel) * T_rh)
        mean_d = sum(st.rho[sel] .* dV_sel) / (sum(dV_sel) * 64.0 * ρ0)
        @test 0.90 <= mean_T <= 1.10
        @test 0.90 <= mean_d <= 1.10
    end

    # ==========================================================================
    # 3. 100-Zone Ensman (1994) Radiative Shocks: SUBC (N=1 vs N=6) & SUPC (N=6)
    # ==========================================================================
    @testset "8.3 100-Zone Ensman (1994) SUBC (N=1 vs N=6) & SUPC (N=6 Multigroup)" begin
        function _ensman_100z(v_piston::Float64, t_stop::Float64, ng::Int)
            nz = 100; γ = 5.0 / 3.0; μ = 0.5; ρ0 = 7.78e-10; T0 = 10.0
            κ0 = 3.115e-10 / ρ0; L_dom = 7.0e10
            edges = ng == 1 ? Float64[] : collect(DEFAULT_MG6_EDGES_EV)
            cfg = TitanConfig(
                mesh         = MeshConfig(geometry = :planar, mode = :lagrangian, regular_centre = false),
                hydro        = HydroConfig(gravity = :none, av_coeff = 2.0, av_linear = 0.15),
                radiation    = RadiationConfig(enabled = true, ngroups = ng, edges_ev = edges,
                                               t_cmb = T0, slab_flux = false,
                                               flux_tie_lo = 0.0, flux_tie_hi = 0.0),
                microphysics = MicrophysicsConfig(eos = :ideal, gamma_ideal = γ, mu_ideal = μ,
                                                  opacity = :constant, kappa_const = κ0,
                                                  kappa_scat_frac = 0.0, kinetics = :none,
                                                  include_deuterium = false, include_h2_ali = false,
                                                  include_nucnet = false, include_neutrinos = false),
                convection   = ConvectionConfig(enabled = false),
                solver       = SolverConfig(integrator = :trbdf2, dt_init = 50.0, dt_min = 1e-2,
                                            dt_max = 1000.0, t_stop = t_stop, max_steps = 800,
                                            newton_tol = 1e-6, dterr_rtol = 0.03, use_krylov = true),
            )
            st = SimState(nz, cfg)
            st.r .= collect(range(0.0, L_dom; length = nz + 1))
            st.rho .= ρ0; st.T .= T0; st.u .= 0.0; st.u[1] = v_piston
            st.m .= [0.0; cumsum(st.rho .* diff(st.r))]
            bg = zeros(ng); planck_group_fracs!(bg, T0, ng, edges)
            for k in 1:nz, g in 1:ng
                st.E[g, k] = max(A_RAD * T0^4 * bg[g], 1e-200)
            end
            bc = BoundarySpec(inner_kind = :piston, outer_kind = :wall, u_inner = v_piston,
                              rad_inner = :reflect, rad_outer = :cmb, T_rad_outer = T0)
            return st, cfg, bc
        end

        st_sub1, cfg_sub1, bc_sub1 = _ensman_100z(6e5, 3.8e4, 1)
        @test run!(st_sub1, cfg_sub1, bc_sub1)[1] == :t_stop
        st_sub6, cfg_sub6, bc_sub6 = _ensman_100z(6e5, 3.8e4, 6)
        @test run!(st_sub6, cfg_sub6, bc_sub6)[1] == :t_stop

        dm1 = st_sub1.rho .* diff(st_sub1.r)
        @test sum(abs.(st_sub1.T .- st_sub6.T) .* dm1) / sum(st_sub1.T .* dm1) < 5e-3
        @test sum(abs.(st_sub1.rho .- st_sub6.rho) .* dm1) / sum(st_sub1.rho .* dm1) < 5e-3
        E1 = vec(sum(st_sub1.E; dims = 1)); E6 = vec(sum(st_sub6.E; dims = 1))
        @test sum(abs.(E1 .- E6) .* diff(st_sub1.r)) / sum(E1 .* diff(st_sub1.r)) < 2e-2

        k_sp = argmax(st_sub6.T)
        T_post = sum(st_sub6.T[2:max(2, k_sp - 4)]) / max(1, k_sp - 5)
        k_pre = findfirst(k -> k > k_sp && st_sub6.rho[k] < 1.15 * 7.78e-10, 1:100)
        @test k_pre !== nothing
        @test 650.0 < T_post < 900.0
        @test st_sub6.T[k_sp] > T_post
        @test st_sub6.T[k_pre] < 0.65 * T_post

        # 100-zone 6-group SUPC (20 km/s)
        st_sup6, cfg_sup6, bc_sup6 = _ensman_100z(20e5, 1.3e4, 6)
        @test run!(st_sup6, cfg_sup6, bc_sup6)[1] == :t_stop
        k_sp2 = argmax(st_sup6.T)
        T_post2 = sum(st_sup6.T[2:max(2, k_sp2 - 4)]) / max(1, k_sp2 - 5)
        k_pre2 = findfirst(k -> k > k_sp2 && st_sup6.rho[k] < 1.15 * 7.78e-10, 1:100)
        @test k_pre2 !== nothing
        @test 4000.0 < T_post2 < 5500.0
        @test st_sup6.T[k_sp2] > T_post2
        @test 0.70 < st_sup6.T[k_pre2] / T_post2 < 1.15
    end

    # ==========================================================================
    # 4. 100-Zone s5_zams15 (15 M☉ Pop III ZAMS Core Convection, N=6 MG — Smoke Test)
    # ==========================================================================
    @testset "8.4 100-Zone s5_zams15 (N=6 Multigroup + TDC + NucNet — 10-Step Onset Smoke Test)" begin
        cfg_zams = TitanConfig(
            mesh = MeshConfig(geometry = :spherical, mode = :lagrangian, regular_centre = true),
            hydro = HydroConfig(gravity = :newtonian, av_coeff = 0.5),
            radiation = RadiationConfig(enabled = true, ngroups = 6,
                                        edges_ev = collect(DEFAULT_MG6_EDGES_EV)),
            microphysics = MicrophysicsConfig(eos = :free_energy, opacity = :stellar_z0,
                                              kinetics = :lte, include_deuterium = false,
                                              include_h2_ali = false, include_nucnet = true,
                                              include_neutrinos = true),
            convection = ConvectionConfig(enabled = true, alpha_mlt = 1.5, alpha_t = 0.01, fb_eps = 0.0),
            solver = SolverConfig(integrator = :be, theta_be = 1.0, dt_init = 1.0e2, dt_min = 1e-2,
                                  dt_max = 1.0e6, newton_tol = 1e-6, newton_max_iter = 25),
        )
        Y_zams = primordial_composition(0.75, 0.25)
        Y_zams[NucNet.IDX[:c12]] = 1e-9 / 12.0
        st, p_out = _polytrope_100z(100, 15.0 * M_SUN, 1.55 * R_SUN, 3.0, cfg_zams; Y_init = Y_zams)
        fill!(st.w, 0.0)
        bg = zeros(6)
        for k in 1:25
            st.T[k] *= 1.0 + 0.30 * (26 - k) / 25.0
            planck_group_fracs!(bg, st.T[k], 6, cfg_zams.radiation.edges_ev)
            for g in 1:6
                st.E[g, k] = max(A_RAD * st.T[k]^4 * bg[g], 1e-200)
            end
        end
        bc = BoundarySpec(inner_kind = :wall, outer_kind = :free, p_outer = p_out,
                          rad_inner = :reflect, rad_outer = :cmb, T_rad_outer = st.T[end])
        L = EqLayout(cfg_zams)
        nk = NKWorkspace(L.neqn, st.nz + 1)
        all_ok = true
        for _ in 1:10
            all_ok &= advance_step!(st, nk, cfg_zams, bc, L).ok
        end
        @test all_ok
        @test all(isfinite, st.T) && all(isfinite, st.rho) && all(isfinite, st.w)
        @test maximum(st.w[2:30]) > 1e3
        @test maximum(st.w[2:30]) > 10.0 * st.w[end - 5]
        @test minimum(st.w) >= -1e-2
    end

    # ==========================================================================
    # 5a. Published Woods et al. (2017) / Haemmerlé et al. (2018) / Chandrasekhar (1964)
    #     SMS GR Instability Collapse Mass M_crit (Exact Derived n=3 + FreeEnergyEOS + NucNet)
    # ==========================================================================
    @testset "8.5a Published Woods17 / Haemmerlé18 SMS GR Collapse Mass M_crit (Zero-Fit Chandrasekhar 1PN)" begin
        # Exact Lane-Emden n = 3 profile (Chandrasekhar 1939): no empirical fits!
        h_le = 5e-4; ξs = Float64[1e-8]; θs = Float64[1.0]; φs = Float64[0.0]
        x_le = 1e-8; y1 = 1.0; y2 = 0.0
        while y1 > 0.0 && x_le < 10.0
            f_le(xx, a, b) = (b, -max(a, 0.0)^3 - 2.0 * b / xx)
            k1 = f_le(x_le, y1, y2)
            k2 = f_le(x_le + 0.5h_le, y1 + 0.5h_le * k1[1], y2 + 0.5h_le * k1[2])
            k3 = f_le(x_le + 0.5h_le, y1 + 0.5h_le * k2[1], y2 + 0.5h_le * k2[2])
            k4 = f_le(x_le + h_le,    y1 + h_le * k3[1],    y2 + h_le * k3[2])
            y1n = y1 + (h_le / 6.0) * (k1[1] + 2k2[1] + 2k3[1] + k4[1])
            y2n = y2 + (h_le / 6.0) * (k1[2] + 2k2[2] + 2k3[2] + k4[2])
            x_le += h_le
            y1n <= 0.0 && break
            y1 = y1n; y2 = y2n
            push!(ξs, x_le); push!(θs, y1); push!(φs, -x_le^2 * y2)
        end
        ξ1 = ξs[end]; μ1 = φs[end]

        function _sms_eps_nuc(ρ::Float64, T::Float64, X::Float64; X_CNO::Float64 = 1.0e-8)
            T < 4e7 && return 0.0
            Y = zeros(NucNet.NS)
            Y[NucNet.IDX[:p]]   = X
            Y[NucNet.IDX[:he4]] = (1.0 - X) / 4.0
            Y[NucNet.IDX[:n14]] = 0.85 * X_CNO / 14.0
            Y[NucNet.IDX[:c12]] = 0.15 * X_CNO / 12.0
            return max(NucNet.eps_nuc(ρ, T, Y), 0.0)
        end

        function _sms_1pn_margin(M_Msun::Float64, X::Float64, κ_gr::Float64)
            Mc = M_Msun * M_SUN
            μ = 4.0 / (3.0 + 5.0 * X)
            # Exact Eddington quartic from P = P_gas + P_rad on n = 3 polytrope
            M_ch_coef = 4.0 * π * μ1 * sqrt(3.0 / (π * A_RAD * G_NEWTON^3)) * (K_BOLTZ / (μ * M_H))^2 / M_SUN
            C_ed = (M_Msun / M_ch_coef)^2
            β = (1.0 / C_ed)^0.25
            for _ in 1:25
                β -= (C_ed * β^4 + β - 1.0) / (4.0 * C_ed * β^3 + 1.0)
            end
            κ_es = 0.20 * (1.0 + X)
            L_edd = 4.0 * π * G_NEWTON * C_LIGHT * Mc / κ_es
            fac_ρ = (A_RAD / 3.0) * (μ * M_H / K_BOLTZ) * (β / (1.0 - β))
            function _Lnuc(Tc::Float64)
                ρc = fac_ρ * Tc^3; α = cbrt(Mc / (4.0 * π * ρc * μ1))
                L_sum = 0.0; npts = 80
                for i in 1:(npts - 1)
                    x1 = ξ1 * (i - 1) / npts; x2 = ξ1 * i / npts; xm = 0.5 * (x1 + x2)
                    idx = clamp(searchsortedlast(ξs, xm), 1, length(ξs) - 1)
                    th = θs[idx]
                    ρi = ρc * th^3
                    L_sum += _sms_eps_nuc(ρi, Tc * th, X) * 4.0 * π * α^3 * ρi * xm^2 * (x2 - x1)
                end
                return L_sum
            end
            Tlo, Thi = 6.0e7, 3.5e8
            for _ in 1:30
                Tm = 0.5 * (Tlo + Thi)
                _Lnuc(Tm) < L_edd ? (Tlo = Tm) : (Thi = Tm)
            end
            Tc = 0.5 * (Tlo + Thi); ρc = fac_ρ * Tc^3; α = cbrt(Mc / (4.0 * π * ρc * μ1)); R = α * ξ1
            # Exact Chandrasekhar (1964, ApJ 140, 417) 1PN GR stability criterion via v2 FreeEnergyEOS
            num = 0.0; den = 0.0; npts = 80
            for i in 1:(npts - 1)
                x1 = ξ1 * (i - 1) / npts; x2 = ξ1 * i / npts; xm = 0.5 * (x1 + x2)
                idx = clamp(searchsortedlast(ξs, xm), 1, length(ξs) - 1)
                th = max(θs[idx], 1e-3)
                st_e = eos_lte(ρc * th^3, Tc * th; X = X, Y = 1.0 - X, pairs = true, radiation = true)
                dV = 4.0 * π * α^3 * xm^2 * (x2 - x1)
                num += (st_e.Γ1 - 4.0 / 3.0) * st_e.P * dV
                den += st_e.P * dV
            end
            return num / den - κ_gr * (2.0 * G_NEWTON * Mc / (R * C_LIGHT^2))
        end

        function _find_Mcrit(X::Float64, κ_gr::Float64)
            lo, hi = 2.0e4, 6.0e5
            for _ in 1:25
                mid = 0.5 * (lo + hi)
                _sms_1pn_margin(mid, X, κ_gr) > 0.0 ? (lo = mid) : (hi = mid)
            end
            return 0.5 * (lo + hi)
        end

        # Full 1PN (κ_GR = 1.1245, Chandrasekhar 1964 / Haemmerlé et al. 2018: ~1.8-2.2e5 M☉ at ZAMS)
        M_full_zams  = _find_Mcrit(0.75, 1.1245)
        # Truncated 1PN (κ_GR = 0.7445, Woods et al. 2017 ApJ 842 L6 KEPLER: ~2.7-3.3e5 M☉ high-Ṁ / ZAMS)
        M_trunc_zams = _find_Mcrit(0.75, 0.7445)
        M_trunc_midH = _find_Mcrit(0.40, 0.7445)
        @test 1.8e5 < M_full_zams  < 2.3e5   # computed: 2.04e5 M☉ (Haemmerlé+18 ~1.8-2.2e5 M☉)
        @test 2.6e5 < M_trunc_zams < 3.5e5   # computed: 3.05e5 M☉ (Woods+17 10 M☉/yr ~3.3e5 M☉)
        @test 1.8e5 < M_trunc_midH < 2.6e5   # computed: 2.15e5 M☉ (Woods+17 mid-H core ~2.2-2.7e5 M☉)
        @test M_full_zams < M_trunc_zams     # full 1PN destabilizes ~33% earlier than truncated 1PN
        @test M_trunc_midH < M_trunc_zams    # higher μ during H burning lowers M_crit
    end

    # ==========================================================================
    # 5b. 100-Zone SMS :tov_1pn vs :newtonian (N=6 MG — 1.5e4 s Dynamical Contraction Smoke Test)
    # ==========================================================================
    @testset "8.5b 100-Zone SMS (:tov_1pn vs :newtonian, N=6 MG — 1.5e4 s Dynamical Contraction Smoke Test)" begin
        function _run_sms_100z(grav_mode::Symbol)
            cfg = TitanConfig(
                mesh = MeshConfig(geometry = :spherical, mode = :lagrangian, regular_centre = true),
                hydro = HydroConfig(gravity = grav_mode, av_coeff = 1.5, av_linear = 0.1),
                radiation = RadiationConfig(enabled = true, ngroups = 6,
                                            edges_ev = collect(DEFAULT_MG6_EDGES_EV)),
                microphysics = MicrophysicsConfig(eos = :free_energy, opacity = :high_t,
                                                  kinetics = :lte, include_deuterium = false,
                                                  include_h2_ali = false, include_nucnet = false,
                                                  include_neutrinos = false),
                convection = ConvectionConfig(enabled = false),
                solver = SolverConfig(integrator = :trbdf2, dt_init = 1.0e2, dt_min = 1e-4,
                                      dt_max = 1.0e5, dterr_rtol = 0.05),
            )
            st, p_out = _polytrope_100z(100, 1.0e5 * M_SUN, 2.0e13, 3.0, cfg)
            bc = BoundarySpec(inner_kind = :wall, outer_kind = :free, p_outer = p_out,
                              rad_inner = :reflect, rad_outer = :cmb, T_rad_outer = st.T[end])
            L = EqLayout(cfg)
            nk = NKWorkspace(L.neqn, st.nz + 1)
            rho0 = st.rho[1]
            t_target = 1.5e4
            for _ in 1:60
                st.time >= t_target && break
                r = advance_step!(st, nk, cfg, bc, L; dt_cap = t_target - st.time)
                @test r.ok
            end
            return st.rho[1] / rho0, minimum(st.u[2:40])
        end
        fac_newt, umin_newt = _run_sms_100z(:newtonian)
        fac_gr,   umin_gr   = _run_sms_100z(:tov_1pn)
        @test fac_gr > 1.05 * fac_newt
        @test umin_gr < umin_newt - 1.0e6
    end

    # ==========================================================================
    # 6. 100-Zone PISN C/O Core (25-Step Pair-Instability Contraction Smoke Test)
    # ==========================================================================
    @testset "8.6 100-Zone Heger02/Kasen11 PISN C/O Core (N=6 MG — 25-Step Pair-Instability Smoke Test)" begin
        cfg_pisn = TitanConfig(
            mesh = MeshConfig(geometry = :spherical, mode = :lagrangian, regular_centre = true),
            hydro = HydroConfig(gravity = :newtonian, av_coeff = 0.5),
            radiation = RadiationConfig(enabled = true, ngroups = 6,
                                        edges_ev = collect(DEFAULT_MG6_EDGES_EV)),
            microphysics = MicrophysicsConfig(eos = :free_energy, opacity = :high_t,
                                              kinetics = :lte, include_deuterium = false,
                                              include_h2_ali = false, include_nucnet = true,
                                              include_neutrinos = true),
            convection = ConvectionConfig(enabled = false),
            solver = SolverConfig(integrator = :be, theta_be = 1.0, dt_init = 0.1, dt_min = 1e-8,
                                  dt_max = 5.0, newton_tol = 1e-6, max_retries = 60),
        )
        Y_co = co_core_composition(X_c12 = 0.2, X_o16 = 0.8)
        st, p_out = _polytrope_100z(100, 80.0 * M_SUN, 3.5e10, 3.0, cfg_pisn; Y_init = Y_co)
        th_c = thermo_from_up((r, t) -> eos_lte_nuc(r, t, view(st.Y_nuc, :, 1), NucNet.ZZ, NucNet.AA),
                              st.rho[1], st.T[1]; radiation = true)
        @test th_c.Γ1 < 4.0 / 3.0

        bc = BoundarySpec(inner_kind = :wall, outer_kind = :free, p_outer = p_out,
                          rad_inner = :reflect, rad_outer = :cmb, T_rad_outer = st.T[end])
        L = EqLayout(cfg_pisn)
        nk = NKWorkspace(L.neqn, st.nz + 1)
        T_c0 = st.T[1]; rho_c0 = st.rho[1]
        X_o16_0 = 16.0 * st.Y_nuc[NucNet.IDX[:o16], 1]
        u_min_seen = 0.0
        for _ in 1:25
            r = advance_step!(st, nk, cfg_pisn, bc, L)
            @test r.ok
            u_min_seen = min(u_min_seen, minimum(st.u))
        end
        @test u_min_seen < -1.0e6
        @test st.T[1] > T_c0
        @test st.rho[1] > rho_c0 || (16.0 * st.Y_nuc[NucNet.IDX[:o16], 1] < X_o16_0)
        @test all(isfinite, st.T) && all(isfinite, st.rho)
    end

    # ==========================================================================
    # 7. 100-Zone ABN02 6-Group Collapse (Fig. 2 Profile Check & 5-Step Early-Epoch Smoke Test)
    #    Note: Full collapse from n_c = 8.3e5 -> 1e12 cm⁻³ (abn02_final_fig2.csv peak) exceeds
    #    CI wall time and requires bundled ExoMol H₂ / HITRAN CIA tables (docs/MISSING_PHYSICS.md).
    # ==========================================================================
    @testset "8.7 100-Zone ABN02 6-Group Collapse (Fig. 2 Profile Check & 5-Step Early-Epoch Smoke Test)" begin
        prob = build_abn02_state(; nz = 100, include_dm = true,
                                 include_convection = false,
                                 integrator = :be, dt_init = 2.0e6, newton_tol = 1e-7)
        L = EqLayout(prob.cfg)
        nk = NKWorkspace(L.neqn, prob.st.nz + 1; max_gmres = 40)
        rho0 = prob.st.rho[1]
        xH2_0 = prob.st.x_chem[I_H2, 1]
        max_imb = 0.0
        for _ in 1:5
            st_prev = copy(prob.st)
            res = advance_step!(prob.st, nk, prob.cfg, prob.bc, L)
            @test res.ok
            rep = check_step_energy(st_prev, prob.st, prob.cfg, prob.bc, res.dt_used, 1.0)
            max_imb = max(max_imb, rep.rel_imbalance)
        end
        @test max_imb < 1e-8
        @test prob.st.rho[1] > rho0
        @test prob.st.x_chem[I_H2, 1] >= xH2_0
        @test minimum(prob.st.u) < 0.0
        L_ir = 4.0 * π * prob.st.r[end]^2 * prob.st.F[1, end]
        @test L_ir > 1.0e35
        @test all(isfinite, prob.st.T) && all(isfinite, prob.st.rho)

        # Quantitative comparison of the 100-zone quasi-static envelope against published
        # Abel, Bryan & Norman (2002, Science 295, 93) Fig. 2 final output (data/abn02_final_fig2.csv)
        fin = load_abn02_csv(joinpath(@__DIR__, "..", "data", "abn02_final_fig2.csv"))
        lr_n, ln_n = fin["n_r"]
        lM_T, lT_T = fin["T_M"]
        lM_f, lf_f = fin["fH2_M"]
        PC_CM_LOC = 3.085677581491367e18
        n_errs = Float64[]; T_errs = Float64[]; f_errs = Float64[]
        lrs_pl = Float64[]; lns_pl = Float64[]
        for k in 1:prob.st.nz
            rm_pc = 0.5 * (prob.st.r[k] + prob.st.r[k + 1]) / PC_CM_LOC
            mm_ms = 0.5 * (prob.st.m[k] + prob.st.m[k + 1]) / M_SUN
            nH_k  = prob.st.rho[k] * prob.cfg.microphysics.x_primordial / M_H
            fH2_k = 2.0 * prob.cfg.microphysics.x_primordial * prob.st.x_chem[I_H2, k]
            if 0.15 <= rm_pc <= 15.0
                push!(n_errs, abs(log10(nH_k) - _lininterp(lr_n, ln_n, log10(rm_pc))))
            end
            if 0.2 <= rm_pc <= 10.0
                push!(lrs_pl, log10(rm_pc)); push!(lns_pl, log10(nH_k))
            end
            if 50.0 <= mm_ms <= 5000.0
                push!(T_errs, abs(log10(prob.st.T[k]) - _lininterp(lM_T, lT_T, log10(mm_ms))))
                push!(f_errs, abs(log10(fH2_k) - _lininterp(lM_f, lf_f, log10(mm_ms))))
            end
        end
        mr = sum(lrs_pl) / length(lrs_pl); mn = sum(lns_pl) / length(lns_pl)
        slope_n = sum((lrs_pl .- mr) .* (lns_pl .- mn)) / sum((lrs_pl .- mr).^2)
        @test maximum(n_errs) < 0.25             # n_H(r) matches ABN02 Fig. 2 final envelope within 0.25 dex
        @test -2.45 < slope_n < -2.05            # ABN02 canonical ρ ∝ r^-2.2 envelope slope (-2.29 measured)
        @test maximum(T_errs) < 0.55             # T(M) within 0.55 dex across 50-5000 Msun envelope
        @test maximum(f_errs) < 0.35             # f_H2(M) within 0.35 dex across 50-5000 Msun envelope
    end
end
