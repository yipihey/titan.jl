using Test
using LinearAlgebra
using ForwardDiff
using Titan
using Titan.Constants
using Titan.Config
using Titan.State
using Titan.FreeEnergyEOS
using Titan.ModelAtom
using Titan.PrimordialNet
using Titan.NucNet
using Titan.LinearResponse
using Titan.Residuals
using Titan.NewtonKrylov
using Titan.Trbdf2
using Titan.ExplorerFrame

@testset "v2-prod Solver, Exact Performance, Cold-Degenerate EOS/CR & Diagnostics Improvements" begin

    @testset "1. Scale-before-squaring GMRES & posmap E_g step dmax" begin
        # Extreme CGS scale (1e160) where ω^2 == 0.0 in IEEE-754 Float64 under naive ω^2 * (a*b) inner products.
        cfg_id = TitanConfig(
            mesh = MeshConfig(geometry = :planar, mode = :lagrangian, regular_centre = false),
            hydro = HydroConfig(gravity = :none),
            radiation = RadiationConfig(enabled = false, ngroups = 0),
            microphysics = MicrophysicsConfig(eos = :ideal, opacity = :constant, kinetics = :none,
                                              include_deuterium = false, include_h2_ali = false,
                                              include_nucnet = false, include_neutrinos = false),
            convection = ConvectionConfig(enabled = false),
        )
        L_id = EqLayout(cfg_id)
        st_id = SimState(2, cfg_id)
        st_id.r .= [0.0, 1.0e180, 2.0e180]
        st_id.rho .= 1.0e-10
        st_id.T .= 1.0e3
        st_id.m .= [0.0, 1.0e170, 2.0e170]
        bc_id = BoundarySpec(inner_kind = :wall, outer_kind = :wall)
        old_id = build_old_stage(st_id, cfg_id)
        sc_id = compute_scales(st_id, cfg_id)
        nk_id = NKWorkspace(L_id.neqn, 3; max_gmres = 20)
        assemble_band!(nk_id, st_id, old_id, sc_id, cfg_id, bc_id, L_id, 1.0e3, 1.0)
        Titan.BlockSolver.factorize!(nk_id.penta, nk_id.E)
        st_p = copy(st_id); st_p.T[1] *= 1.01
        δ0 = zeros(nk_id.n)
        residual!(nk_id.R0, δ0, st_p, old_id, sc_id, cfg_id, bc_id, L_id, 1.0e3, 1.0)
        nb_n = length(nk_id.R0)
        rjmax = zeros(Float64, nb_n)
        for kb in 1:nk_id.nb, o in -2:2
            (1 <= kb + o <= nk_id.nb) || continue
            M = nk_id.E[o + 3]
            for i in 1:nk_id.neqn, j in 1:nk_id.neqn
                rjmax[(kb - 1) * nk_id.neqn + i] = max(rjmax[(kb - 1) * nk_id.neqn + i], abs(M[i, j, kb]))
            end
        end
        rmer = [max(rjmax[i], abs(nk_id.R0[i]), 1.0) for i in 1:nb_n]
        ωm = [1.0 / rmer[i] for i in 1:nb_n]   # energy row rmer ~ 1e181 -> ωm^2 == 0.0, R0^2 == Inf!
        @test minimum(ωm)^2 == 0.0
        @test maximum(abs, nk_id.R0)^2 == Inf
        δ_id = zeros(nb_n)
        gm = NewtonKrylov.gmres_solve!(δ_id, nk_id, st_p, old_id, sc_id, cfg_id, bc_id, L_id, 1.0e3, 1.0, ωm; row_mer = rmer)
        @test gm.ok
        @test gm.iters >= 1
        @test gm.relres < 1.0e-8
        @test all(isfinite, δ_id)
        ns_res = newton_solve!(st_p, old_id, nk_id, cfg_id, bc_id, L_id, 1.0e3, 1.0)
        @test ns_res.converged

        # Verify _measure_step_dmax eliminates algebraic cancellation lock on draining trace E_g rows
        cfg_rad = TitanConfig(
            radiation = RadiationConfig(enabled = true, ngroups = 6),
            microphysics = MicrophysicsConfig(eos = :ideal, opacity = :constant, kinetics = :none,
                                              include_deuterium = false, include_h2_ali = false,
                                              include_nucnet = false, include_neutrinos = false),
            convection = ConvectionConfig(enabled = false),
        )
        L_rad = EqLayout(cfg_rad)
        st_rad = SimState(2, cfg_rad)
        st_rad.E .= 1.0e-2
        st_rad.E[6, 1] = 1.0e-20   # trace draining group: w_row ~ 1e-18 / 1e-8 = 1e-10
        w_row = ones(L_rad.neqn * 3)
        idx_E6 = L_rad.iE0 + 2 * 6 - 1
        w_row[idx_E6] = 1.0e-10
        δ_rad = zeros(L_rad.neqn * 3)
        δ_rad[idx_E6] = -1.0e9     # huge negative posmap drain: E_new / E_old = posmap(-1e9) ~ 1e-9, physical ΔE/ΣE ~ 1e-18!
        dm, _ = NewtonKrylov._measure_step_dmax(st_rad, δ_rad, w_row, L_rad, 1.0e-8, 1.0)
        @test dm < 1.0e-9          # old w_row * |δ| gave 0.1 >> newton_tol and locked convergence!
        δ_rad[idx_E6] = 1.0e-5
        dm_small, _ = NewtonKrylov._measure_step_dmax(st_rad, δ_rad, w_row, L_rad, 1.0e-8, 1.0)
        @test isapprox(dm_small, 1.0e-10 * (Residuals.posmap(1.0e-5) - 1.0); rtol = 1.0e-14)
    end

    @testset "2. _predict_lagrangian! boundary invariance & cell-inversion rollback" begin
        cfg = TitanConfig(
            mesh = MeshConfig(geometry = :spherical, mode = :lagrangian, regular_centre = true),
            radiation = RadiationConfig(enabled = false, ngroups = 0),
            microphysics = MicrophysicsConfig(eos = :ideal, opacity = :constant, kinetics = :none,
                                              include_deuterium = false, include_h2_ali = false,
                                              include_nucnet = false, include_neutrinos = false),
            convection = ConvectionConfig(enabled = false),
        )
        st0 = SimState(3, cfg)
        st0.r .= [0.0, 1.0e10, 2.0e10, 3.0e10]
        st0.rho .= [1.0e-6, 5.0e-7, 2.0e-7]
        st0.u .= [1.0e5, -1.0e8, 2.0e8, -5.0e7]   # non-zero u[1], u[4] to test wall pinning
        bc_wall = BoundarySpec(inner_kind = :wall, outer_kind = :wall)
        stp = copy(st0)
        Trbdf2._predict_lagrangian!(stp, st0, cfg, bc_wall, 10.0)
        @test stp.r[1] == 0.0
        @test stp.r[4] == st0.r[4]
        @test stp.r[2] == st0.r[2] + st0.u[2] * 10.0
        @test stp.r[3] == st0.r[3] + st0.u[3] * 10.0
        # Cell-inversion rollback
        stp_inv = copy(st0)
        Trbdf2._predict_lagrangian!(stp_inv, st0, cfg, bc_wall, 1.0e5)
        @test stp_inv.r == st0.r
    end

    @testset "3. LinearResponse Smith complex division & nested-Dual workspace exactness" begin
        CC = LinearResponse.CC
        # Exact bit-identity inside normal exponent range
        a_n = CC(1.2345678901234567, -2.345678901234567)
        b_n = CC(3.456789012345678, 4.567890123456789)
        d_ref = (b_n.re * b_n.re + b_n.im * b_n.im)
        q_ref = CC((a_n.re * b_n.re + a_n.im * b_n.im) / d_ref, (a_n.im * b_n.re - a_n.re * b_n.im) / d_ref)
        q_got = a_n / b_n
        @test q_got.re === q_ref.re && q_got.im === q_ref.im

        # Overflow/underflow safety at |b| = 1e200 and 1e-200
        q_hi = CC(3.0e200, -4.0e200) / CC(1.0e200, 2.0e200)
        @test isapprox(q_hi.re, -1.0; rtol = 1.0e-15)
        @test isapprox(q_hi.im, -2.0; rtol = 1.0e-15)
        q_lo = CC(3.0e-200, -4.0e-200) / CC(1.0e-200, 2.0e-200)
        @test isapprox(q_lo.re, -1.0; rtol = 1.0e-15)
        @test isapprox(q_lo.im, -2.0; rtol = 1.0e-15)
    end

    @testset "4. Cold-degenerate FreeEnergyEOS, ModelAtom log-gauge & PrimordialNet nested memo" begin
        # Cold-degenerate FreeEnergyEOS at ρ = 1e3 g/cm³, T = 30..200 K (Z = 0 and Z = 0.02)
        for Z in (0.0, 0.02), T in (30.0, 50.0, 100.0, 200.0)
            eq = FreeEnergyEOS.equilibrate(1.0e3, T; X = 0.75 * (1.0 - Z), Y = 0.25 * (1.0 - Z), Z = Z)
            @test eq.ok
            @test isfinite(eq.ne) && eq.ne > 0.0
            lte = FreeEnergyEOS.eos_lte(1.0e3, T; X = 0.75 * (1.0 - Z), Y = 0.25 * (1.0 - Z), Z = Z)
            @test isfinite(lte.P) && lte.P > 0.0 && isfinite(lte.e) && isfinite(lte.cs)
        end

        # Coupled cold-degenerate _eval_eos_cr (Float64 + Dual) across ρ ∈ [10, 1e3], T ∈ [35, 300] K
        cfg_cr = TitanConfig(
            radiation = RadiationConfig(enabled = true, ngroups = 6),
            microphysics = MicrophysicsConfig(eos = :free_energy, opacity = :multigroup_primordial,
                                              kinetics = :primordial_coupled,
                                              include_deuterium = true, include_h2_ali = false,
                                              include_nucnet = false, include_neutrinos = false),
            convection = ConvectionConfig(enabled = false),
        )
        x_cd = [1.0 - 1.0e-10, 1.0e-14, 1.0 - 1.0e-6, 1.0e-12, 2.6e-5, 1.0e-16]
        for ρ in (10.0, 1.0e3), T in (35.0, 100.0, 300.0)
            Eg = fill(1.0e-30, 6)
            p, u, cs, cr = Residuals._eval_eos_cr(ρ, T, cfg_cr; x_chem = x_cd, E_g = Eg, dr = 1.0e7)
            @test isfinite(p) && isfinite(u) && isfinite(cs)
            @test all(isfinite, (cr.H.S_eff, cr.He1.S_eff, cr.He2.S_eff))
            gT = ForwardDiff.derivative(t -> Residuals._eval_eos_cr(ρ, t, cfg_cr; x_chem = x_cd, E_g = Eg, dr = 1.0e7)[2], T)
            @test isfinite(gT)
        end

        # Nested-Dual memoization in PrimordialNet.equilibrium_constants (outer-constant partials)
        D1 = ForwardDiff.Dual{Nothing, Float64, 4}(3000.0, ForwardDiff.Partials((1.0, 0.0, 0.0, 0.0)))
        D2 = ForwardDiff.Dual{Int, typeof(D1), 2}(D1, ForwardDiff.Partials((zero(D1), zero(D1))))
        eq1 = PrimordialNet.equilibrium_constants(D2, 1.0e2, 1.0e6, 1.0e3, 1.0e5, 10.0, 1.0, 1.0e3)
        eq2 = PrimordialNet.equilibrium_constants(D2, 1.0e2, 1.0e6, 1.0e3, 1.0e5, 10.0, 1.0, 1.0e3)
        @test eq1 === eq2
    end

    @testset "5. Radiative ExplorerFrame Rosseland optical depth & NucNet dirty proc_out" begin
        cfg_rad = TitanConfig(
            radiation = RadiationConfig(enabled = true, ngroups = 6),
            microphysics = MicrophysicsConfig(eos = :free_energy, opacity = :multigroup_primordial,
                                              kinetics = :primordial_coupled,
                                              include_deuterium = true, include_h2_ali = false,
                                              include_nucnet = false, include_neutrinos = false),
            convection = ConvectionConfig(enabled = false),
        )
        st = SimState(8, cfg_rad)
        st.r .= collect(range(0.0, 1.0e13; length = 9))
        st.rho .= 1.0e-10
        st.T .= collect(range(8000.0, 3000.0; length = 8))
        st.m .= [0.0; cumsum([st.rho[k] * (4π / 3) * (st.r[k + 1]^3 - st.r[k]^3) for k in 1:8])]
        PrimordialNet.init_x_chem_lte!(st.x_chem, st.rho, st.T, 0.75, 0.25; include_D = true)
        for k in 1:8, g in 1:6
            st.E[g, k] = max(1.0e-3 * A_RAD * st.T[k]^4, 1.0e-30)
        end
        bc = BoundarySpec(inner_kind = :wall, outer_kind = :free, rad_inner = :reflect, rad_outer = :vacuum)
        sink = Dict{Symbol,Any}()
        L_r = EqLayout(cfg_rad)
        old_r = build_old_stage(st, cfg_rad)
        sc_r = compute_scales(st, cfg_rad)
        residual!(zeros(L_r.neqn * 9), zeros(L_r.neqn * 9), st, old_r, sc_r, cfg_rad, bc, L_r, 1.0e3, 1.0; diag_out = sink)
        @test haskey(sink, :kapR)
        @test all(x -> isfinite(x) && x > 0.0, sink[:kapR])
        fd = explorer_frame(st, cfg_rad; bc = bc)
        F = Dict(f[1] => f[3] for f in fd.fields)
        @test all(isfinite, F["logtau"])
        @test all(isfinite, F["Gamma"])

        # NucNet dirty proc_out buffer zeroed cleanly even below burning threshold (T < 1e5 K)
        Y = zeros(NucNet.NS); Y[NucNet.I_P] = 0.75; Y[NucNet.I_HE4] = 0.25 / 4.0
        dY = fill(NaN, NucNet.NS)
        proc = fill(123.0, 9)
        eps_n, eps_nu = NucNet.network_rates!(dY, 1.0e-5, 5.0e4, Y; proc_out = proc)
        @test all(==(0.0), proc)
        @test all(isfinite, dY)
        @test isfinite(eps_n) && isfinite(eps_nu)
    end

end
