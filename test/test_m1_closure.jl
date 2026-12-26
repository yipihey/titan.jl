module M1ClosureTests

using Test
using LinearAlgebra
using ForwardDiff
using ForwardDiff: Dual, value
using Titan
using Titan.Constants
using Titan.Config
using Titan.State
using Titan.MeshMotion: face_area, zone_volume
using Titan.MultigroupRad: levermore_chi_f2, m1_eddfac!
using Titan.Residuals
using Titan.NewtonKrylov
using Titan.Trbdf2: advance_step!
using Titan.EnergyLedger: check_trbdf2_energy

include(joinpath(@__DIR__, "..", "benchmarks", "abn02_popiii.jl"))

@testset "Local Spherical M1 Closure (Levermore 1984 + Auer Sphericality)" begin
    @testset "Config TOML canonical VEF bytes vs M1 round-trip" begin
        cfg_vef = TitanConfig()
        @test cfg_vef.radiation.closure === :vef
        toml_vef = config_to_toml(cfg_vef)
        @test !occursin("closure", toml_vef)
        @test config_from_toml(toml_vef) == cfg_vef

        cfg_m1 = TitanConfig(radiation = RadiationConfig(closure = :m1))
        @test cfg_m1 != cfg_vef
        toml_m1 = config_to_toml(cfg_m1)
        @test occursin("closure = \"m1\"", toml_m1)
        @test config_from_toml(toml_m1) == cfg_m1

        @test_throws ArgumentError validate_config(TitanConfig(radiation = RadiationConfig(closure = :invalid)))
        @test_throws ArgumentError validate_config(TitanConfig(
            mesh = MeshConfig(geometry = :spherical, mode = :eulerian, regular_centre = true),
            radiation = RadiationConfig(closure = :m1, transient_ir = true, outer_bc = :cmb, t_cmb = 54.5)))
    end

    @testset "m1_eddfac! asymptotic limits, bath superposition, Wien-tail safety, and AD smoothness" begin
        nz = 12
        ng = 2
        r  = vcat(0.0, exp.(range(log(1.0e10), log(1.0e15); length = nz)))
        A  = [face_area(rj, true) for rj in r]
        dV = [zone_volume(r[k], r[k + 1], true) for k in 1:nz]
        f_edd = zeros(ng, nz)
        h_edd = zeros(ng, nz + 1)
        g_out = zeros(ng)

        # 1. Isotropic / zero-flux equilibrium (with CMB bath in group 1 and vacuum in group 2)
        E_bg = [1.0e-7, 0.0]
        E0 = zeros(ng, nz)
        E0[1, :] .= E_bg[1]
        E0[2, :] .= 1.0e-250   # deep Wien-tail underflow-guard floor
        F0 = zeros(ng, nz + 1)
        m1_eddfac!(f_edd, h_edd, g_out, E0, F0, r, A, dV, E_bg, true, true, true)
        @test all(f_edd .=== (1.0 / 3.0))
        @test all(h_edd .=== 0.0)
        @test all(g_out .=== 0.5)

        # 2. Point-source radial free streaming on top of isotropic CMB bath in group 1 & vacuum in group 2
        L_src = 1.0e38
        E_str = zeros(ng, nz)
        F_str = zeros(ng, nz + 1)
        F_str[:, 1] .= 0.0
        for j in 2:(nz + 1)
            F_str[1, j] = L_src / A[j]
            F_str[2, j] = L_src / A[j]
        end
        for k in 1:nz
            E_beam = (0.5 * (A[k] * F_str[1, k] + A[k + 1] * F_str[1, k + 1]) * (r[k + 1] - r[k]) / dV[k]) / C_LIGHT
            E_str[1, k] = E_bg[1] + E_beam
            E_str[2, k] = E_beam
        end
        m1_eddfac!(f_edd, h_edd, g_out, E_str, F_str, r, A, dV, E_bg, true, true, true)
        for k in 2:nz
            E_beam = E_str[2, k]
            f_true_1 = ((1.0 / 3.0) * E_bg[1] + E_beam) / (E_bg[1] + E_beam)
            @test isapprox(f_edd[1, k], f_true_1; rtol = 3.0e-3)
            @test isapprox(f_edd[2, k], 1.0; rtol = 3.0e-3)
            @test 1.0 / 3.0 <= f_edd[1, k] <= 1.0
            @test 1.0 / 3.0 <= f_edd[2, k] <= 1.0
        end
        @test isapprox(g_out[1], 1.0; rtol = 2.0e-3)
        @test isapprox(g_out[2], 1.0; rtol = 2.0e-3)
        @test all(h_edd[2, 2:(nz + 1)] .> 0.99)

        # 3. ForwardDiff vs centered finite differences across F = 0, photospheric, and super-streaming trials
        for q_fac in (-2.5, -0.95, -0.35, 0.0, 0.25, 0.95, 1.0, 2.5), bg in (0.0, 1.0)
            function eval_vec(v)
                El = reshape([v[1], v[2]], 1, 2)
                Fl = reshape([0.0, v[3], v[4]], 1, 3)
                rl = [0.0, 1.0e12, 2.0e12]
                Al = [face_area(x, true) for x in rl]
                Vl = [zone_volume(rl[1], rl[2], true), zone_volume(rl[2], rl[3], true)]
                fe = similar(El)
                he = similar(Fl)
                go = Vector{eltype(v)}(undef, 1)
                m1_eddfac!(fe, he, go, El, Fl, rl, Al, Vl, [bg], true, true, bg > 0.0)
                return vcat(vec(fe), vec(he), go)
            end
            E_base = 2.0
            x0 = [E_base + bg, 0.5 * E_base + bg, q_fac * C_LIGHT * E_base, 0.5 * q_fac * C_LIGHT * E_base]
            J_ad = ForwardDiff.jacobian(eval_vec, x0)
            @test all(isfinite, J_ad)
            for c in 1:4
                h_fd = 1.0e-6 * max(abs(x0[c]), 1.0)
                xp = copy(x0); xp[c] += h_fd
                xm = copy(x0); xm[c] -= h_fd
                col_fd = (eval_vec(xp) .- eval_vec(xm)) ./ (2.0 * h_fd)
                @test isapprox(J_ad[:, c], col_fd; rtol = 5.0e-5, atol = 1.0e-8)
            end
        end
    end

    @testset "Exact pentadiagonal Jacobian (J_b == J), nkcheck, and TR-BDF2 EnergyLedger on Pop III M1" begin
        nz = 16
        # (a) Pure LTE + M1 radiation: verify BandAssembly J_b * v matches jv_ad!(v) to machine precision!
        cfg_lte = TitanConfig(
            mesh = MeshConfig(geometry = :spherical, mode = :eulerian, regular_centre = true, outer_bc = :wall),
            hydro = HydroConfig(gravity = :newtonian),
            radiation = RadiationConfig(enabled = true, closure = :m1, ngroups = 6, outer_bc = :cmb, t_cmb = 54.5, flux_tie_hi = 0.0),
            microphysics = MicrophysicsConfig(eos = :ideal, opacity = :constant, kinetics = :none,
                                              include_nucnet = false, include_neutrinos = false),
            convection = ConvectionConfig(enabled = false),
        )
        validate_config(cfg_lte)
        st_l = SimState(nz, cfg_lte)
        st_l.r .= vcat(0.0, exp.(range(log(1.0e11), log(1.0e15); length = nz)))
        for k in 1:nz
            dV = zone_volume(st_l.r[k], st_l.r[k + 1], true)
            st_l.rho[k] = 1.0e-10 * (1.0 + 10.0 * exp(-k / 3.0))
            st_l.m[k + 1] = st_l.m[k] + st_l.rho[k] * dV
            st_l.T[k] = 300.0 + 2.0e4 * exp(-k / 2.5)
            for g in 1:6
                st_l.E[g, k] = 1.0e-6 * exp(-0.4 * k - 0.3 * g) + 1.0e-8
            end
        end
        for j in 2:(nz + 1)
            st_l.u[j] = -1.0e5 * sin(0.3 * j)
            for g in 1:6
                st_l.F[g, j] = 0.25 * C_LIGHT * st_l.E[g, min(j, nz)]
            end
        end
        bc_l = BoundarySpec(inner_kind = :wall, outer_kind = :wall, rad_inner = :reflect, rad_outer = :cmb, T_rad_outer = 54.5)
        L_l  = EqLayout(cfg_lte)
        old_l = build_old_stage(st_l, cfg_lte)
        sc_l  = Residuals.compute_scales(st_l, cfg_lte)
        nk_l  = NKWorkspace(L_l.neqn, nz + 1; max_gmres = 40)
        NewtonKrylov.assemble_band!(nk_l, st_l, old_l, sc_l, cfg_lte, bc_l, L_l, 1.0e4, 1.0; precond_only = false)
        n_l = L_l.neqn * (nz + 1)
        v_l = [sin(1.1 * i + 0.2) for i in 1:n_l]; v_l ./= norm(v_l)
        Jv_exact = zeros(n_l)
        NewtonKrylov.jv_ad!(Jv_exact, v_l, st_l, old_l, sc_l, cfg_lte, bc_l, L_l, 1.0e4, 1.0)
        Jv_band = zeros(n_l)
        for kb in 1:(nz + 1), o in -2:2
            cb = kb + o
            (1 <= cb <= nz + 1) || continue
            M = nk_l.E[o + 3]
            roff = (kb - 1) * L_l.neqn
            coff = (cb - 1) * L_l.neqn
            for j in 1:L_l.neqn, i in 1:L_l.neqn
                Jv_band[roff + i] += M[i, j, kb] * v_l[coff + j]
            end
        end
        @test norm(Jv_band .- Jv_exact) / norm(Jv_exact) < 1.0e-10

        # (b) Full coupled Pop III state (6-group M1, PrimordialNet + D, TDC, NucNet, Neutrinos): nkcheck & EnergyLedger
        prob = build_abn02_state(; nz = nz, include_dm = true, include_convection = true,
                                 include_nucnet = true, include_neutrinos = true, mesh_mode = :lagrangian)
        r_cfg = prob.cfg.radiation
        cfg = TitanConfig(
            mesh = prob.cfg.mesh,
            hydro = prob.cfg.hydro,
            radiation = RadiationConfig(
                enabled = r_cfg.enabled, closure = :m1, ngroups = r_cfg.ngroups,
                edges_ev = r_cfg.edges_ev, t_cmb = r_cfg.t_cmb, outer_bc = r_cfg.outer_bc,
                slab_flux = r_cfg.slab_flux, slab_tie = r_cfg.slab_tie,
                flux_tie_lo = r_cfg.flux_tie_lo, flux_tie_hi = r_cfg.flux_tie_hi,
                lya_pressure = r_cfg.lya_pressure, compton = r_cfg.compton),
            microphysics = prob.cfg.microphysics,
            convection = prob.cfg.convection,
            solver = prob.cfg.solver,
            output = prob.cfg.output,
        )
        validate_config(cfg)
        st = copy(prob.st)
        bc = prob.bc

        # Test nkcheck on smooth hot state at both θ = 1.0 and θ = 0.5
        st_chk = copy(st)
        old_chk = build_old_stage(st_chk, cfg)
        st_chk.w[2:nz] .= 1.0e3
        for j in 2:nz; st_chk.u[j] *= 1.0 + 1.0e-3 * sin(0.41 * j + 0.3); end
        st_chk.u[1] = 0.1 * maximum(abs, st_chk.u)
        for k in 1:(nz ÷ 2); st_chk.T[k] *= 3.0; end
        for (θ, dt) in ((1.0, 2.0e6), (0.5, 1.0e5))
            chk = nkcheck(st_chk, old_chk, cfg, bc, dt, θ)
            @test chk.max_rel_err < 1.0e-5
        end

        # Advance 5 TR-BDF2 steps and verify exact discrete total-energy ledger conservation
        L = EqLayout(cfg)
        nk = NKWorkspace(L.neqn, nz + 1; max_gmres = cfg.solver.gmres_max_iter)
        st_g = copy(st)
        for step_i in 1:5
            st_prev = copy(st)
            res = advance_step!(st, nk, cfg, bc, L; st_g_out = st_g)
            @test res.ok
            if res.mode === :trbdf2
                rep = check_trbdf2_energy(st_prev, st_g, st, cfg, bc, res.dt_used)
                @test rep.rel_imbalance < 1.0e-12
            end
        end

        # (c) Verify _blend_pos_θ, _bernoulli_atten, exact band == GMRES frozen operator, and active UV front nkcheck + EnergyLedger
        @test Residuals._blend_pos_θ(3.5, 3.5, 0.5) === 3.5
        @test Residuals._blend_pos_θ(1.0e-250, 1.0e-250, 0.5) === 1.0e-250
        @test isapprox(Residuals._blend_pos_θ(1.0e-40, 1.0, 0.5), 3.0e-40; rtol = 1.0e-14)
        @test isapprox(ForwardDiff.derivative(x -> Residuals._blend_pos_θ(x, 2.0, 0.5), 2.0), 0.5; rtol = 1.0e-14)
        @test isapprox(ForwardDiff.derivative(x -> Residuals._blend_pos_θ(x, 2.0, 0.5), 1.0e-40), 3.0; rtol = 1.0e-12)
        for τ in (0.0, 1.0e-8, 9.9e-5, 1.1e-4, 1.0, 25.0, 300.0)
            v_b = Residuals._bernoulli_atten(τ)
            @test 0.0 <= v_b <= 1.0
            if 0.0 < τ < 100.0
                @test isapprox(v_b * (-expm1(-τ)) / τ, exp(-τ); rtol = 1.0e-12)
                d_ad = ForwardDiff.derivative(Residuals._bernoulli_atten, τ)
                h_t  = max(1.0e-7 * τ, 1.0e-11)
                d_fd = (Residuals._bernoulli_atten(τ + h_t) - Residuals._bernoulli_atten(τ - h_t)) / (2.0 * h_t)
                @test isapprox(d_ad, d_fd; rtol = 1.0e-5, atol = 1.0e-10)
            end
        end

        # Hot central core + sharp ionizing-UV front outside continuum photosphere (`flux_tie_hi > 0`)
        st_uv = copy(prob.st)
        for k in 1:nz
            if k <= 4
                st_uv.rho[k] = 1.0e-7
                st_uv.T[k]   = 6.0e4
                st_uv.x_chem[1, k] = 0.9999
                st_uv.x_chem[2, k] = 1.0e-12
                st_uv.x_chem[3, k] = 0.10
                st_uv.x_chem[4, k] = 0.8999
            elseif k <= 8
                st_uv.rho[k] = 1.0e-13
                st_uv.T[k]   = 2.2e4
                st_uv.x_chem[1, k] = 0.9995
                st_uv.x_chem[2, k] = 1.0e-12
                st_uv.x_chem[3, k] = 0.98
                st_uv.x_chem[4, k] = 0.019
            else
                st_uv.rho[k] = 1.0e-13
                st_uv.T[k]   = 1500.0
            end
            dV = zone_volume(st_uv.r[k], st_uv.r[k + 1], true)
            st_uv.m[k + 1] = st_uv.m[k] + st_uv.rho[k] * dV
            b_k = zeros(6)
            Titan.MultigroupRad.planck_group_fracs!(b_k, st_uv.T[k], 6, cfg.radiation.edges_ev)
            for g in 1:6
                st_uv.E[g, k] = max(A_RAD * st_uv.T[k]^4 * b_k[g], 1.0e-20)
            end
        end
        old_uv = build_old_stage(st_uv, cfg)
        st_uv.w[2:nz] .= 1.0e3
        for j in 2:nz; st_uv.u[j] += 1.0e3 * sin(0.5 * j); end
        st_uv.u[1] = 10.0
        chk_uv = nkcheck(st_uv, old_uv, cfg, bc, 1.0e3, 0.5)
        @test chk_uv.max_rel_err < 5.0e-5

        # Verify J_b * v == jv_ad!(v; freeze_nonlocal = true) across the active UV front!
        cfg_eul = TitanConfig(mesh = MeshConfig(geometry = :spherical, mode = :eulerian, regular_centre = true, outer_bc = :inflow),
                              hydro = cfg.hydro, radiation = cfg.radiation, microphysics = cfg.microphysics,
                              convection = ConvectionConfig(enabled = false), solver = cfg.solver, output = cfg.output)
        L_eu  = EqLayout(cfg_eul)
        old_eu = build_old_stage(st_uv, cfg_eul)
        sc_eu  = Residuals.compute_scales(st_uv, cfg_eul)
        nk_eu  = NKWorkspace(L_eu.neqn, nz + 1; max_gmres = 40)
        NewtonKrylov.assemble_band!(nk_eu, st_uv, old_eu, sc_eu, cfg_eul, bc, L_eu, 1.0e3, 0.5; precond_only = false)
        n_eu = L_eu.neqn * (nz + 1)
        v_eu = [cos(0.7 * i + 0.1) for i in 1:n_eu]
        for j in 1:(nz + 1); v_eu[(j - 1) * L_eu.neqn + L_eu.ir] = 0.0; end
        v_eu[L_eu.iu] = 0.0
        v_eu ./= norm(v_eu)
        Jv_frz = zeros(n_eu)
        NewtonKrylov.jv_ad!(Jv_frz, v_eu, st_uv, old_eu, sc_eu, cfg_eul, bc, L_eu, 1.0e3, 0.5; freeze_nonlocal = true)
        Jv_bnd = zeros(n_eu)
        for kb in 1:(nz + 1), o in -2:2
            cb = kb + o
            (1 <= cb <= nz + 1) || continue
            M = nk_eu.E[o + 3]
            roff = (kb - 1) * L_eu.neqn
            coff = (cb - 1) * L_eu.neqn
            for j in 1:L_eu.neqn, i in 1:L_eu.neqn
                Jv_bnd[roff + i] += M[i, j, kb] * v_eu[coff + j]
            end
        end
        @test norm(Jv_bnd .- Jv_frz) / norm(Jv_frz) < 1.0e-10
    end
end

end # module M1ClosureTests
