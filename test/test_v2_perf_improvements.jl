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

    @testset "6. Wave-2 exact isbits CRTripletThermo, _LRTagOuter<_LRTagInner memo & missing-subspace Jv" begin
        @test isbitstype(ModelAtom.CRTripletThermo{Float64})
        edges = collect(Float64, Titan.Constants.DEFAULT_MG6_EDGES_EV)
        Eg = fill(1.0e-12, 6)
        # Exact equivalence between solve_cr_triplet_thermo and solve_cr_triplet (Float64 & nested Dual)
        cr_full = ModelAtom.solve_cr_triplet(8500.0, 1.0e8, 1.0e9, 1.0e8, 8.0e7, 1.0e6, 1.0e3, Eg, 6, edges;
                                             dr = 1.0e9, nc = 1.18e9, need_opac = false)
        cr_th = ModelAtom.solve_cr_triplet_thermo(8500.0, 1.0e8, 1.0e9, 1.0e8, 8.0e7, 1.0e6, 1.0e3, Eg, 6, edges;
                                                  dr = 1.0e9, nc = 1.18e9)
        @test cr_th.E_exc === (cr_full.H.E_exc + cr_full.He1.E_exc + cr_full.He2.E_exc)
        @test cr_th.P_ub === (cr_full.H.P_ub + cr_full.He1.P_ub + cr_full.He2.P_ub)
        @test cr_th.net_ion_H === cr_full.H.net_ion
        @test cr_th.net_ion_He1 === cr_full.He1.net_ion
        @test cr_th.net_ion_He2 === cr_full.He2.net_ion
        @test cr_th.S_eff_H === cr_full.H.S_eff
        @test cr_th.α_eff_ne_H === cr_full.H.α_eff_ne

        # Nested Dual where outer tag < inner tag (_LRTagOuter ≺ _LRTagInner): outer partials live in value(x)
        DOut = ForwardDiff.Dual{LinearResponse._LRTagOuter, Float64, 4}
        DIn  = ForwardDiff.Dual{LinearResponse._LRTagInner, DOut, 4}
        t_o0 = DOut(6500.0, ForwardDiff.Partials((0.0, 0.0, 0.0, 0.0)))
        t_in = DIn(t_o0, ForwardDiff.Partials((one(DOut), zero(DOut), zero(DOut), zero(DOut))))
        eq_a = PrimordialNet.equilibrium_constants(t_in, 1.0e4, 1.0e7, 1.0e4, 1.0e6, 1.0e2, 1.0, 1.0e3)
        eq_b = PrimordialNet.equilibrium_constants(t_in, 1.0e4, 1.0e7, 1.0e4, 1.0e6, 1.0e2, 1.0, 1.0e3)
        @test eq_a === eq_b

        # Verify warm-Hessian missing-subspace J·v split matches fresh cold-cache directional J·v on full nonlocal system
        cfg_nl = TitanConfig(
            radiation = RadiationConfig(enabled = true, ngroups = 6),
            microphysics = MicrophysicsConfig(eos = :free_energy, opacity = :multigroup_primordial,
                                              kinetics = :primordial_coupled,
                                              include_deuterium = true, include_h2_ali = false,
                                              include_nucnet = false, include_neutrinos = false),
            convection = ConvectionConfig(enabled = true),
        )
        st_nl = SimState(6, cfg_nl)
        st_nl.r .= collect(range(0.0, 6.0e12; length = 7))
        st_nl.rho .= 1.0e-10
        st_nl.T .= collect(range(9500.0, 4500.0; length = 6))
        st_nl.w .= 1.0e4
        st_nl.m .= [0.0; cumsum([st_nl.rho[k] * (4π / 3) * (st_nl.r[k + 1]^3 - st_nl.r[k]^3) for k in 1:6])]
        PrimordialNet.init_x_chem_lte!(st_nl.x_chem, st_nl.rho, st_nl.T, 0.75, 0.25; include_D = true)
        for k in 1:6, g in 1:6
            st_nl.E[g, k] = max(1.0e-2 * A_RAD * st_nl.T[k]^4, 1.0e-25)
        end
        bc_nl = BoundarySpec(inner_kind = :wall, outer_kind = :free, rad_inner = :reflect, rad_outer = :vacuum)
        L_nl = EqLayout(cfg_nl)
        old_nl = build_old_stage(st_nl, cfg_nl)
        sc_nl = compute_scales(st_nl, cfg_nl)
        nk_nl = NKWorkspace(L_nl.neqn, 7; max_gmres = 10)

        v_nl = [sin(0.37 * i) + 0.25 * cos(1.13 * i) for i in 1:nk_nl.n]
        jv_cold = zeros(nk_nl.n)
        NewtonKrylov.jv_ad!(jv_cold, v_nl, st_nl, old_nl, sc_nl, cfg_nl, bc_nl, L_nl, 1.0e4, 0.5; nk = nk_nl)

        assemble_band!(nk_nl, st_nl, old_nl, sc_nl, cfg_nl, bc_nl, L_nl, 1.0e4, 0.5)
        jv_warm = zeros(nk_nl.n)
        NewtonKrylov.jv_ad!(jv_warm, v_nl, st_nl, old_nl, sc_nl, cfg_nl, bc_nl, L_nl, 1.0e4, 0.5; nk = nk_nl)
        @test norm(jv_warm .- jv_cold) / max(norm(jv_cold), 1.0e-30) < 1.0e-14
    end

    @testset "7. Wave-3 3-tier @inferred type stability & canonical Dual batching exactness" begin
        D1   = NewtonKrylov._NKJvDual
        D8   = ForwardDiff.Dual{Nothing, Float64, 8}
        D43  = NewtonKrylov._NKBandDual
        DOut = ForwardDiff.Dual{LinearResponse._LRTagOuter, Float64, 4}
        DIn  = ForwardDiff.Dual{LinearResponse._LRTagInner, DOut, 4}

        # (a) 3-tier @inferred on NucNet.network_rates!
        Y0 = zeros(NucNet.NS)
        Y0[NucNet.I_P] = 0.70; Y0[NucNet.I_HE4] = 0.28 / 4.0
        Y0[NucNet.I_C12] = 0.01 / 12.0; Y0[NucNet.I_O16] = 0.01 / 16.0
        for S in (Float64, D8, DIn)
            dY_s = zeros(S, NucNet.NS)
            Y_s  = S[convert(S, y) for y in Y0]
            res_nuc = @inferred NucNet.network_rates!(dY_s, convert(S, 1.0e2), convert(S, 2.0e8), Y_s)
            @test res_nuc isa Tuple{S, S}
        end

        # (b) @inferred on FreeEnergyEOS equilibrium, LTE EOS, LteCache, eos_lte_nuc, eos_lte_up
        for Z in (0.0, 0.02)
            X = 0.75 * (1.0 - Z); Y = 0.25 * (1.0 - Z)
            eq = @inferred FreeEnergyEOS.equilibrate(1.0e-4, 1.2e4; X = X, Y = Y, Z = Z)
            @test eq.ok
            lte = @inferred FreeEnergyEOS.eos_lte(1.0e-4, 1.2e4; X = X, Y = Y, Z = Z)
            @test isfinite(lte.P) && isfinite(lte.e)
        end
        tab_lte = Titan.LteCache.get_lte_table(0.75, 0.25, 0.0)
        for S in (Float64, D8, D43), (ρ_t, T_t) in ((1.0e-4, 1.5e4), (1.0e2, 4.0e4))
            up_tab = @inferred Titan.LteCache.lte_eos(tab_lte, convert(S, ρ_t), convert(S, T_t))
            @test up_tab isa Tuple{S, S}
            up_dir = @inferred FreeEnergyEOS.eos_lte_up(convert(S, ρ_t), convert(S, T_t), 0.73, 0.25, 0.02)
            @test up_dir isa Tuple{S, S}
            Yn_s = S[convert(S, max(y, 1.0e-30)) for y in Y0]
            up_nuc = @inferred FreeEnergyEOS.eos_lte_nuc(convert(S, 1.0e1), convert(S, 5.0e6), Yn_s, NucNet.ZZ, NucNet.AA)
            @test up_nuc isa Tuple{S, S}
        end

        # Verify bit-identical 43-lane IFT batching in eos_lte_nuc vs 1-lane ForwardDiff.Dual
        p_rho = ntuple(c -> 0.1 * sin(0.7 * c), Val(43))
        p_T   = ntuple(c -> 500.0 * cos(0.5 * c), Val(43))
        ρ43 = D43(1.5, ForwardDiff.Partials(p_rho))
        T43 = D43(2.5e5, ForwardDiff.Partials(p_T))
        Y43 = D43[D43(max(Y0[i], 1.0e-30), ForwardDiff.Partials(ntuple(c -> (c == i ? 1.0e-4 : 0.0), Val(43)))) for i in 1:NucNet.NS]
        u43, P43 = FreeEnergyEOS.eos_lte_nuc(ρ43, T43, Y43, NucNet.ZZ, NucNet.AA)
        for c in 1:43
            ρ1 = D1(1.5, ForwardDiff.Partials((p_rho[c],)))
            T1 = D1(2.5e5, ForwardDiff.Partials((p_T[c],)))
            Y1 = D1[D1(max(Y0[i], 1.0e-30), ForwardDiff.Partials((c == i ? 1.0e-4 : 0.0,))) for i in 1:NucNet.NS]
            u1, P1 = FreeEnergyEOS.eos_lte_nuc(ρ1, T1, Y1, NucNet.ZZ, NucNet.AA)
            @test isapprox(ForwardDiff.partials(u43)[c], ForwardDiff.partials(u1)[1]; rtol = 1.0e-14)
            @test isapprox(ForwardDiff.partials(P43)[c], ForwardDiff.partials(P1)[1]; rtol = 1.0e-14)
        end

        # (c) 4-tier @inferred & 2nd-order Hessian exactness on metal_ions_fixed_hhe
        for S in (Float64, D8, D43, DIn)
            mc_s = FreeEnergyEOS.metal_comp_from_z(convert(S, 1.0e-6), 0.02)
            hi_s = @inferred FreeEnergyEOS.metal_ions_fixed_hhe(
                convert(S, 1.0e-6), convert(S, 1.8e4),
                convert(S, 1.0e8), convert(S, 1.0e15), convert(S, 2.0e15),
                convert(S, 3.0e14), convert(S, 1.0e14), convert(S, 1.0e10),
                convert(S, 2.1e15), mc_s
            )
            @test hi_s isa FreeEnergyEOS.HeavyIons{S}
            @test hi_s.active
        end
        # Verify nested-Dual _MetalNestedDual14 Hessian matches exact unbatched IFT (1e-14) and central FD (1e-5)
        x_m0 = [1.8e4, 2.0e15, 2.1e15, 1.0e-6]
        mc_m0 = FreeEnergyEOS.metal_comp_from_z(x_m0[4], 0.02)
        m_primal, ok_m0, _ = FreeEnergyEOS._solve_metals_fixed(
            mc_m0, x_m0[1], (1.0e8, 1.0e15, x_m0[2], 3.0e14, 1.0e14, 1.0e10), x_m0[3]
        )
        @test ok_m0
        function f_metal_vec(x)
            mc_x = FreeEnergyEOS.metal_comp_from_z(x[4], 0.02)
            hi_x = FreeEnergyEOS.metal_ions_fixed_hhe(x[4], x[1], 1.0e8, 1.0e15, x[2], 3.0e14, 1.0e14, 1.0e10, x[3], mc_x)
            return [hi_x.ne_I, hi_x.e_ion_I, hi_x.S53_I, hi_x.v_ub_I]
        end
        function f_metal_unbatched(x)
            S_x = eltype(x)
            mc_x = FreeEnergyEOS.metal_comp_from_z(x[4], 0.02)
            sp_x = (convert(S_x, 1.0e8), convert(S_x, 1.0e15), x[2], convert(S_x, 3.0e14), convert(S_x, 1.0e14), convert(S_x, 1.0e10))
            kw_x = (; pairs = true, coulomb = true, hs = true, par = FreeEnergyEOS.DEFAULT_HSPAR)
            m_x = FreeEnergyEOS._metal_fields_lift(m_primal, x[1], sp_x, x[3], mc_x, kw_x)
            hi_x = FreeEnergyEOS.eval_metal_stages(mc_x, x[1], exp(m_x[5]), m_x[1], m_x[2], m_x[3], m_x[4])[1]
            return [hi_x.ne_I, hi_x.e_ion_I, hi_x.S53_I, hi_x.v_ub_I]
        end
        J_m = x -> ForwardDiff.jacobian(f_metal_vec, x)
        H_ad = ForwardDiff.jacobian(x -> vec(J_m(x)), x_m0)
        H_unb = ForwardDiff.jacobian(x -> vec(ForwardDiff.jacobian(f_metal_unbatched, x)), x_m0)
        @test norm(H_ad .- H_unb) / norm(H_unb) < 1.0e-14
        H_fd = zeros(size(H_ad))
        for j in 1:4
            hj = 1.0e-5 * x_m0[j]
            xp = copy(x_m0); xp[j] += hj
            xm = copy(x_m0); xm[j] -= hj
            H_fd[:, j] = (vec(J_m(xp)) .- vec(J_m(xm))) ./ (2.0 * hj)
            @test norm(H_ad[:, j] .- H_fd[:, j]) / max(norm(H_fd[:, j]), 1.0e-30) < 1.0e-5
        end

        # (d) 3-tier @inferred on eval_opacity, eval_eos, and _eval_eos_cr_thermo + >20-lane multi-batch residual! exactness
        cfg_m = TitanConfig(
            radiation = RadiationConfig(enabled = true, ngroups = 6),
            microphysics = MicrophysicsConfig(eos = :free_energy, opacity = :high_t,
                                              kinetics = :primordial_coupled,
                                              include_deuterium = true, include_h2_ali = false,
                                              include_nucnet = true, include_neutrinos = true),
            convection = ConvectionConfig(enabled = true),
        )
        x_c0 = [0.4, 1.0e-6, 0.1, 1.0e-5, 1.0e-5, 1.0e-9]
        E_g0 = fill(1.0e-4, 6)
        for S in (Float64, D8, DIn)
            Ys = S[convert(S, max(y, 1.0e-30)) for y in Y0]
            xs = S[convert(S, z) for z in x_c0]
            Es = S[convert(S, e) for e in E_g0]
            op_s = @inferred Residuals.eval_opacity(convert(S, 1.0e-7), convert(S, 1.4e4), cfg_m; Y_nuc = Ys)
            @test op_s isa Tuple{S, S, S}
            if !(S === DIn)
                eos_s = @inferred Residuals.eval_eos(convert(S, 1.0e-7), convert(S, 1.4e4), cfg_m;
                                                     Y_nuc = Ys, x_chem = xs, E_g = Es, dr = convert(S, 1.0e10))
                @test eos_s isa Tuple{S, S, S}
            end
            AllowedTh = Union{Tuple{S, S, S, Nothing}, Tuple{S, S, S, ModelAtom.CRTripletThermo{S}}}
            th_s = @inferred AllowedTh Residuals._eval_eos_cr_thermo(convert(S, 1.0e-7), convert(S, 1.4e4), cfg_m;
                                                                     Y_nuc = Ys, x_chem = xs, E_g = Es, dr = convert(S, 1.0e10))
            @test th_s isa Tuple{S, S, S, ModelAtom.CRTripletThermo{S}}
        end

        # Full 43-lane active Dual{43} residual! (tests multi-batch submask merging when n_act > 20)
        cfg_mb = TitanConfig(
            radiation = RadiationConfig(enabled = true, ngroups = 6),
            microphysics = MicrophysicsConfig(eos = :free_energy, opacity = :multigroup_primordial,
                                              kinetics = :primordial_coupled,
                                              include_deuterium = true, include_h2_ali = false,
                                              include_nucnet = true, include_neutrinos = false),
            convection = ConvectionConfig(enabled = true),
        )
        st_mb = SimState(2, cfg_mb)
        st_mb.r .= [0.0, 1.0e12, 2.0e12]
        st_mb.rho .= 1.0e-9; st_mb.T .= [1.2e4, 8.0e3]; st_mb.w .= 1.0e4
        st_mb.m .= [0.0; cumsum([st_mb.rho[k] * (4π / 3) * (st_mb.r[k + 1]^3 - st_mb.r[k]^3) for k in 1:2])]
        PrimordialNet.init_x_chem_lte!(st_mb.x_chem, st_mb.rho, st_mb.T, 0.73, 0.25; include_D = true)
        for k in 1:2
            st_mb.Y_nuc[:, k] .= Y0
            st_mb.E[:, k] .= 1.0e-6
        end
        bc_mb = BoundarySpec(inner_kind = :wall, outer_kind = :free, rad_inner = :reflect, rad_outer = :vacuum)
        L_mb = EqLayout(cfg_mb)
        old_mb = build_old_stage(st_mb, cfg_mb)
        sc_mb = compute_scales(st_mb, cfg_mb)
        n_mb = L_mb.neqn * 3
        # Seed all 43 lanes simultaneously across zone 1 + zone 2 (> 23 active inputs per zone!)
        δ43 = [D43(0.0, ForwardDiff.Partials(ntuple(c -> (mod1(i, 43) == c ? 1.0 : 0.0), Val(43)))) for i in 1:n_mb]
        R43 = Vector{D43}(undef, n_mb)
        residual!(R43, δ43, st_mb, old_mb, sc_mb, cfg_mb, bc_mb, L_mb, 1.0e3, 0.5; freeze_nonlocal = false)
        for c in (1, 17, 25, 43)
            δ1 = [D1(0.0, ForwardDiff.Partials((mod1(i, 43) == c ? 1.0 : 0.0,))) for i in 1:n_mb]
            R1 = Vector{D1}(undef, n_mb)
            residual!(R1, δ1, st_mb, old_mb, sc_mb, cfg_mb, bc_mb, L_mb, 1.0e3, 0.5; freeze_nonlocal = false)
            p43 = [ForwardDiff.partials(R43[i])[c] for i in 1:n_mb]
            p1  = [ForwardDiff.partials(R1[i])[1]  for i in 1:n_mb]
            @test norm(p43 .- p1) / max(norm(p1), 1.0e-30) < 1.0e-13
        end
    end

    @testset "8. Wave-4 sharded _TCache, CRTripletSummary & MetalList exactness" begin
        D1    = NewtonKrylov._NKJvDual
        D43   = NewtonKrylov._NKBandDual
        edges = collect(Float64, Titan.Constants.DEFAULT_MG6_EDGES_EV)
        ot6   = MultigroupOpacity.get_opacity_table(6, edges)

        function check_atom_sum_eq(as::ModelAtom.CRAtomSummary, af::ModelAtom.CRAtomResult,
                                   cr_m::ModelAtom.CRAtom, ng::Int)
            @test as.S_eff === af.S_eff
            @test as.α_eff_ne === af.α_eff_ne
            @test as.net_ion === af.net_ion
            @test as.Γ_1 === af.Γ_1
            @test as.α_tot === af.α_tot
            @test as.Λ_bb_tot === af.Λ_bb_tot
            @test as.Λ_rec === af.Λ_rec
            @test as.E_exc === af.E_exc
            @test as.P_ub === af.P_ub
            for g in 1:ng
                @test as.Λ_bb_g[g] === af.Λ_bb_g[g]
                @test as.α_bf_net_g[g] === af.α_bf_net_g[g]
                @test as.α_E_sp_g[g] === af.α_E_sp_g[g]
            end
            S = eltype(af.n_lev)
            sh_ref = zeros(S, ModelAtom.CR_SUMMARY_NSH)
            if cr_m.Z == 0
                sh_ref[1] = af.n_lev[1]
                for i in 2:cr_m.N
                    cr_m.shell_n[i] == 2 && (sh_ref[2] += af.n_lev[i])
                end
            else
                for i in 1:cr_m.N
                    sn = cr_m.shell_n[i]
                    sn <= ModelAtom.CR_SUMMARY_NSH && (sh_ref[sn] += af.n_lev[i])
                end
            end
            for s in 1:ModelAtom.CR_SUMMARY_NSH
                @test as.n_sh[s] === sh_ref[s]
            end
        end

        clear_sharded_tcache!() = ModelAtom.clear_tcache!()

        # (a) Bit-identical CRTripletSummary vs CRTripletResult across Float64, Dual{1}, Dual{43}, and edge paths
        E6_f = [1.0e-7, 2.5e-6, 8.0e-6, 3.0e-7, 1.2e-8, 4.0e-10]
        b6_f = fill(1.0 / 6.0, 6)
        for S in (Float64, D1, D43)
            seed = (v, scale) -> S === Float64 ? v :
                (S === D1 ? D1(v, ForwardDiff.Partials((scale,))) :
                 D43(v, ForwardDiff.Partials(ntuple(c -> scale * sin(0.31 * c), Val(43)))))
            T_s    = seed(1.35e4, 120.0)
            ne_s   = seed(2.4e13, 1.0e11)
            nHI_s  = seed(5.0e14, 2.0e12)
            nHII_s = seed(2.1e13, 1.0e11)
            nHeI_s = seed(4.0e13, 2.0e11)
            nHe2_s = seed(2.5e12, 1.0e10)
            nHe3_s = seed(5.0e10, 1.0e8)
            dr_s   = seed(1.0e10, 1.0e7)
            Eg_s   = S[seed(E6_f[g], 0.01 * E6_f[g]) for g in 1:6]
            bg_s   = S[convert(S, b6_f[g]) for g in 1:6]

            tr_sum = ModelAtom.solve_cr_triplet_summary(T_s, ne_s, nHI_s, nHII_s, nHeI_s, nHe2_s, nHe3_s,
                                                        Eg_s, 6, edges; dr = dr_s)
            tr_ful = ModelAtom.solve_cr_triplet(T_s, ne_s, nHI_s, nHII_s, nHeI_s, nHe2_s, nHe3_s,
                                                Eg_s, 6, edges; dr = dr_s)
            mH, mHe1, mHe2 = tr_ful.models
            check_atom_sum_eq(tr_sum.H,   tr_ful.H,   mH,   6)
            check_atom_sum_eq(tr_sum.He1, tr_ful.He1, mHe1, 6)
            check_atom_sum_eq(tr_sum.He2, tr_ful.He2, mHe2, 6)

            # Bit-identical MultigroupOpacity with CRTripletSummary vs CRTripletResult
            cR_s, kP_s, kE_s, em_s = zeros(S, 6), zeros(S, 6), zeros(S, 6), zeros(S, 6)
            cR_f, kP_f, kE_f, em_f = zeros(S, 6), zeros(S, 6), zeros(S, 6), zeros(S, 6)
            ρ_s = seed(1.0e-9, 1.0e-11)
            nHm_s, nH2_s = seed(1.0e6, 1.0e4), seed(1.0e8, 1.0e6)
            MultigroupOpacity.eval_multigroup_opacity!(cR_s, kP_s, kE_s, em_s, ρ_s, T_s, Eg_s, bg_s,
                nHI_s, nHII_s, nH2_s, nHeI_s, nHe2_s, nHe3_s, ne_s, nHm_s, ot6; cr_trip = tr_sum)
            MultigroupOpacity.eval_multigroup_opacity!(cR_f, kP_f, kE_f, em_f, ρ_s, T_s, Eg_s, bg_s,
                nHI_s, nHII_s, nH2_s, nHeI_s, nHe2_s, nHe3_s, ne_s, nHm_s, ot6; cr_trip = tr_ful)
            @test all(cR_s .=== cR_f)
            @test all(kP_s .=== kP_f)
            @test all(kE_s .=== kE_f)
            @test all(em_s .=== em_f)
        end

        # Edge paths on solve_cr_triplet_summary: zero-partial Dual fast path, zero abundance, and T <= 0 NaN
        z1 = zero(D1)
        Eg_z1 = D1[D1(e) for e in E6_f]
        tr_zp_s = ModelAtom.solve_cr_triplet_summary(D1(1.1e4), D1(1.0e13), D1(2.0e14), D1(1.0e13),
                                                     D1(2.0e13), D1(1.0e11), z1, Eg_z1, 6, edges)
        tr_zp_f = ModelAtom.solve_cr_triplet(D1(1.1e4), D1(1.0e13), D1(2.0e14), D1(1.0e13),
                                             D1(2.0e13), D1(1.0e11), z1, Eg_z1, 6, edges)
        mH, mHe1, mHe2 = tr_zp_f.models
        check_atom_sum_eq(tr_zp_s.H,   tr_zp_f.H,   mH,   6)
        check_atom_sum_eq(tr_zp_s.He1, tr_zp_f.He1, mHe1, 6)
        check_atom_sum_eq(tr_zp_s.He2, tr_zp_f.He2, mHe2, 6)

        tr_bad = ModelAtom.solve_cr_triplet_summary(-100.0, 1.0e12, 1.0e14, 1.0e12, 1.0e13, 1.0e10, 1.0e8,
                                                    E6_f, 6, edges)
        @test isnan(tr_bad.H.S_eff) && isnan(tr_bad.He1.E_exc) && isnan(tr_bad.He2.Λ_bb_g[1])

        # (b) MetalList & GasComp pooling integrity across _comp_from_xyz, _comp_from_nuc, and precomp_eos_lte_nuc
        Y_m = zeros(NucNet.NS)
        Y_m[NucNet.I_P] = 0.70; Y_m[NucNet.I_HE4] = 0.28 / 4.0
        Y_m[NucNet.I_C12] = 0.005 / 12.0; Y_m[NucNet.I_O16] = 0.008 / 16.0
        Y_m[NucNet.I_NE20] = 0.002 / 20.0; Y_m[NucNet.I_MG24] = 0.002 / 24.0
        Y_m[NucNet.I_SI28] = 0.002 / 28.0; Y_m[NucNet.I_NI56] = 0.001 / 56.0
        c_xyz = FreeEnergyEOS._comp_from_xyz(1.0e-3, 0.70, 0.28, 0.02)
        @test c_xyz.metals isa FreeEnergyEOS.MetalList{Float64}
        @test length(c_xyz.metals) == 3
        c_d1 = FreeEnergyEOS._gc_convert(D1, c_xyz)
        @test c_d1.metals isa FreeEnergyEOS.MetalList{D1}
        @test length(c_d1.metals) == length(c_xyz.metals)
        c_val = FreeEnergyEOS._gc_value(Float64, c_d1)
        for m_idx in 1:length(c_xyz.metals)
            @test c_val.metals[m_idx] === c_xyz.metals[m_idx]
        end

        pc_nuc = FreeEnergyEOS.precomp_eos_lte_nuc(1.0e1, 2.5e5, Y_m, NucNet.ZZ, NucNet.AA)
        u_pre, P_pre = FreeEnergyEOS.eos_lte_nuc(D1(1.0e1, ForwardDiff.Partials((0.2,))),
                                                 D1(2.5e5, ForwardDiff.Partials((400.0,))),
                                                 D1[D1(y) for y in Y_m], NucNet.ZZ, NucNet.AA; precomp = pc_nuc)
        u_dir, P_dir = FreeEnergyEOS.eos_lte_nuc(D1(1.0e1, ForwardDiff.Partials((0.2,))),
                                                 D1(2.5e5, ForwardDiff.Partials((400.0,))),
                                                 D1[D1(y) for y in Y_m], NucNet.ZZ, NucNet.AA)
        @test isapprox(ForwardDiff.value(u_pre), ForwardDiff.value(u_dir); rtol = 1.0e-14)
        @test isapprox(ForwardDiff.partials(u_pre)[1], ForwardDiff.partials(u_dir)[1]; rtol = 1.0e-14)
        @test isapprox(ForwardDiff.partials(P_pre)[1], ForwardDiff.partials(P_dir)[1]; rtol = 1.0e-14)

        # (c) Multi-threaded _SHARDED_TCACHE determinism under concurrent cache misses & hits
        clear_sharded_tcache!()
        Ts_mt = [4500.0 + 350.0 * (k % 17) for k in 1:64]
        ref_mt = [ModelAtom.solve_cr_triplet_summary(Ts_mt[k], 1.0e13, 2.0e14, 1.0e13, 2.0e13, 1.0e11, 1.0e8,
                                                     E6_f, 6, edges).H.S_eff for k in 1:64]
        clear_sharded_tcache!()
        got_mt = zeros(Float64, 64)
        Titan.Constants.titan_pfor(64) do k
            got_mt[k] = ModelAtom.solve_cr_triplet_summary(Ts_mt[k], 1.0e13, 2.0e14, 1.0e13, 2.0e13, 1.0e11, 1.0e8,
                                                           E6_f, 6, edges).H.S_eff
        end
        @test got_mt == ref_mt && all(got_mt .=== ref_mt)
    end

    @testset "9. Wave-5 Quintic-Hermite CR table, stack/spline HeavyIons, Schur PentaSolver & Shamanskii NK" begin
        # (a) Compact 31-level runtime He I + Quintic-Hermite _TRateTable accuracy, C² knot continuity & LTE detailed balance
        cr_H, cr_He1, cr_He2 = ModelAtom.DEFAULT_CR_MG6
        @test cr_H.N == 26
        @test cr_He1.N == 35
        @test cr_He2.N == 26
        @test ModelAtom.build_he1().levels |> length == 99   # standalone default nmax = 40 preserved

        for cr in (cr_H, cr_He1, cr_He2)
            tab = ModelAtom._get_trate_table(cr)
            ws  = ModelAtom._atom_ws(Float64, cr.N, cr.ng)
            b_tab = ModelAtom._TBlock{Float64}()
            b_dir = ModelAtom._TBlock{Float64}()
            ModelAtom._ensure_tblock!(b_tab, cr)
            ModelAtom._ensure_tblock!(b_dir, cr)
            for T_test in (75.3, 412.7, 3890.0, 14230.0, 93500.0, 1.37e6)
                b_tab.use_tab = true;  b_tab.coll_done = false; b_tab.ion_done = false
                b_dir.use_tab = false; b_dir.coll_done = false; b_dir.ion_done = false
                ModelAtom._eval_ttab_pan_tail!(b_tab, tab, cr, T_test)
                ModelAtom._tb_pan_tail!(b_dir, ws, cr, T_test)
                ModelAtom._tb_coll!(b_tab, ws, cr, T_test)
                ModelAtom._tb_coll!(b_dir, ws, cr, T_test)
                ModelAtom._tb_ion!(b_tab, ws, cr, T_test)
                ModelAtom._tb_ion!(b_dir, ws, cr, T_test)
                for c_idx in eachindex(cr.colls)
                    cr.colls[c_idx].kind == UInt8(3) && continue
                    @test isapprox(b_tab.qd[c_idx], b_dir.qd[c_idx]; rtol = 3.0e-4, atol = 1.0e-40)
                    @test isapprox(b_tab.qu[c_idx], b_dir.qu[c_idx]; rtol = 3.0e-4, atol = 1.0e-40)
                end
                for i in 1:cr.N
                    @test isapprox(b_tab.qi[i],  b_dir.qi[i];  rtol = 1.0e-4, atol = 1.0e-40)
                    @test isapprox(b_tab.qiu[i], b_dir.qiu[i]; rtol = 1.0e-4, atol = 1.0e-40)
                end
            end
        end

        # Verify C² continuity across an exact _TRateTable knot boundary & < 1e-13 LTE detailed balance
        edges6 = RadiationConfig().edges_ev
        u_k25 = ModelAtom._TTAB_UMIN + 150 * ModelAtom._TTAB_DU
        T_knot = exp(u_k25)
        E_bb = let b = zeros(6)
            Titan.MultigroupRad.planck_group_fracs!(b, T_knot, 6, edges6)
            (Constants.A_RAD * T_knot^4) .* b
        end
        f_seff(T_x) = ModelAtom.solve_cr_triplet_summary(T_x, 1.0e14, 1.0e15, 1.0e14, 1.0e14, 1.0e13, 1.0e11,
                                                         fill(convert(typeof(T_x), 1.0e-5), 6), 6, edges6).H.S_eff
        d2_lo = ForwardDiff.derivative(t -> ForwardDiff.derivative(f_seff, t), T_knot * (1.0 - 1.0e-7))
        d2_hi = ForwardDiff.derivative(t -> ForwardDiff.derivative(f_seff, t), T_knot * (1.0 + 1.0e-7))
        @test isapprox(d2_lo, d2_hi; rtol = 1.0e-4)

        eq_lte = FreeEnergyEOS.equilibrate(1.0e-8, T_knot; X = 0.75, Y = 0.25, Z = 0.0)
        b_lte = zeros(6)
        Titan.MultigroupRad.planck_group_fracs!(b_lte, T_knot, 6, edges6)
        rhs_lte = PrimordialNet.primordial_rhs(1.0e-8, T_knot,
            eq_lte.nHp / (1.0e-8 * 0.75 / Constants.M_H),
            2.0 * eq_lte.nH2 / (1.0e-8 * 0.75 / Constants.M_H),
            eq_lte.nHep / (1.0e-8 * 0.25 / Constants.M_HE),
            eq_lte.nHepp / (1.0e-8 * 0.25 / Constants.M_HE),
            E_bb, b_lte, Titan.MultigroupOpacity.get_opacity_table(6, edges6).pt; X = 0.75, Y = 0.25, dr = 1.0e12)
        res_lte = rhs_lte.cr_trip.H
        @test abs(res_lte.net_ion) / max(res_lte.S_eff * eq_lte.nH, res_lte.α_eff_ne * eq_lte.nHp, 1.0e-30) < 1.0e-10
        @test abs(res_lte.Λ_bb_tot) / max(sum(abs(res_lte.α_E_sp_g[g]) for g in 1:6) * Constants.C_LIGHT, 1.0e-30) < 1.0e-10

        # (b) Stack NTuple{5} :exact Metal solver + 3D Catmull-Rom :spline HeavyIons & AD consistency
        mc_sol = FreeEnergyEOS.metal_comp_from_z(1.0e-6, 0.014)
        for (ρ_t, T_t, ne_t) in ((1.0e-10, 8.5e3, 2.0e12), (1.0e-6, 3.2e4, 1.5e16), (1.0e-3, 1.8e5, 3.0e20))
            mc_t = FreeEnergyEOS.metal_comp_from_z(ρ_t, 0.014)
            nH_t = 0.70 * ρ_t / Constants.M_H
            nHe_t = 0.286 * ρ_t / (4.0 * Constants.M_H)
            hi_ex = FreeEnergyEOS.metal_ions_fixed_hhe(ρ_t, T_t, 0.0, 0.2 * nH_t, 0.8 * nH_t,
                                                       0.1 * nHe_t, 0.7 * nHe_t, 0.2 * nHe_t, ne_t, mc_t; mode = :exact)
            hi_sp = FreeEnergyEOS.metal_ions_fixed_hhe(ρ_t, T_t, 0.0, 0.2 * nH_t, 0.8 * nH_t,
                                                       0.1 * nHe_t, 0.7 * nHe_t, 0.2 * nHe_t, ne_t, mc_t; mode = :spline)
            @test isfinite(hi_ex.ne_I) && isfinite(hi_sp.ne_I)
            @test isapprox(hi_sp.n_I,  hi_ex.n_I;  rtol = 1.0e-12)
            @test isapprox(hi_sp.ne_I, hi_ex.ne_I; rtol = 0.08, atol = 1.0e-4 * hi_ex.n_I)

            for md in (:exact, :spline)
                g_T = T_x -> begin
                    mc_x = FreeEnergyEOS.metal_comp_from_z(convert(typeof(T_x), ρ_t), 0.014)
                    zT = zero(T_x)
                    FreeEnergyEOS.metal_ions_fixed_hhe(convert(typeof(T_x), ρ_t), T_x, zT,
                        convert(typeof(T_x), 0.2 * nH_t), convert(typeof(T_x), 0.8 * nH_t),
                        convert(typeof(T_x), 0.1 * nHe_t), convert(typeof(T_x), 0.7 * nHe_t),
                        convert(typeof(T_x), 0.2 * nHe_t), convert(typeof(T_x), ne_t), mc_x; mode = md).ne_I
                end
                ad_dT = ForwardDiff.derivative(g_T, T_t)
                eps_T = 1.0e-6 * T_t
                fd_dT = (g_T(T_t + eps_T) - g_T(T_t - eps_T)) / (2.0 * eps_T)
                @test isapprox(ad_dT, fd_dT; rtol = 1.0e-5, atol = 1.0e-10 * abs(hi_ex.n_I / T_t))
            end
        end

        # (c) Block-Schur PentaSolver exactness vs dense linear solve when passive columns decouple
        neq_t, nb_t = 10, 8
        core_idx = [1, 2, 3, 4, 5, 10]
        pass_idx = [6, 7, 8, 9]
        E_tup = ntuple(_ -> zeros(Float64, neq_t, neq_t, nb_t), 5)
        A_dense = zeros(Float64, neq_t * nb_t, neq_t * nb_t)
        for kb in 1:nb_t, o in -2:2
            cb = kb + o
            (1 <= cb <= nb_t) || continue
            M = E_tup[o + 3]
            for ic in core_idx, jc in core_idx
                v = (ic == jc && o == 0) ? (5.0 + 0.3 * ic) : 0.08 * sin(1.7 * ic + 0.9 * jc + 0.5 * kb + o)
                M[ic, jc, kb] = v
            end
            for ip in pass_idx, jc in core_idx
                M[ip, jc, kb] = 0.05 * cos(1.1 * ip + 0.7 * jc + 0.4 * kb - o)
            end
            for ip in pass_idx
                M[ip, ip, kb] = (o == 0) ? (4.0 + 0.2 * ip) : (-0.25 / (abs(o) + 1))
            end
            r0 = (kb - 1) * neq_t; c0 = (cb - 1) * neq_t
            A_dense[(r0 + 1):(r0 + neq_t), (c0 + 1):(c0 + neq_t)] .= view(M, :, :, kb)
        end
        ps = Titan.BlockSolver.PentaSolver(neq_t, nb_t)
        @test Titan.BlockSolver.factorize!(ps, E_tup)
        @test ps.npass == length(pass_idx)
        rhs_t = [sin(0.63 * i) for i in 1:(neq_t * nb_t)]
        x_ps  = zeros(Float64, neq_t * nb_t)
        Titan.BlockSolver.solve!(x_ps, ps, rhs_t)
        x_ref = A_dense \ rhs_t
        @test isapprox(x_ps, x_ref; rtol = 1.0e-12)

        # (d) Config validation/TOML round-trip + Dual{25} Schur & Shamanskii NewtonKrylov solve equivalence
        cfg_w5 = TitanConfig(
            mesh = MeshConfig(geometry = :spherical, mode = :lagrangian, regular_centre = true, outer_bc = :constant_p),
            microphysics = MicrophysicsConfig(metal_eos_mode = :spline),
            solver = SolverConfig(integrator = :trbdf2, dt_init = 5.0e2, newton_tol = 1.0e-9,
                                  precond_reuse_max = 4, precond_first_order_lresp = true, precond_schur_nuc = true),
        )
        validate_config(cfg_w5)
        cfg_rt = Config.config_from_dict(Config.config_to_dict(cfg_w5))
        @test cfg_rt.microphysics.metal_eos_mode == :spline
        @test cfg_rt.solver.precond_reuse_max == 4
        @test cfg_rt.solver.precond_first_order_lresp == true
        @test cfg_rt.solver.precond_schur_nuc == true
        @test_throws ErrorException validate_config(TitanConfig(microphysics = MicrophysicsConfig(metal_eos_mode = :bogus)))
        @test_throws ErrorException validate_config(TitanConfig(solver = SolverConfig(precond_reuse_max = -1)))

        cfg_ref = TitanConfig(
            mesh = cfg_w5.mesh,
            microphysics = MicrophysicsConfig(metal_eos_mode = :exact),
            solver = SolverConfig(integrator = :trbdf2, dt_init = 5.0e2, newton_tol = 1.0e-9,
                                  precond_reuse_max = 0, precond_first_order_lresp = false, precond_schur_nuc = false),
        )
        cfg_fast = TitanConfig(
            mesh = cfg_w5.mesh,
            microphysics = MicrophysicsConfig(metal_eos_mode = :exact),
            solver = SolverConfig(integrator = :trbdf2, dt_init = 5.0e2, newton_tol = 1.0e-9,
                                  precond_reuse_max = 4, precond_first_order_lresp = true, precond_schur_nuc = true),
        )
        st0 = SimState(6, cfg_ref)
        st0.r .= collect(range(0.0, 6.0e16; length = 7))
        for k in 1:6
            st0.rho[k] = 2.0e-15 * exp(-0.18 * (k - 1))
            st0.T[k]   = 1200.0 * exp(-0.12 * (k - 1))
            st0.m[k + 1] = st0.m[k] + (4.0 * π / 3.0) * (st0.r[k + 1]^3 - st0.r[k]^3) * st0.rho[k]
            b_k = zeros(6)
            Titan.MultigroupRad.planck_group_fracs!(b_k, st0.T[k], 6, cfg_ref.radiation.edges_ev)
            for g in 1:6
                st0.E[g, k] = max(Constants.A_RAD * st0.T[k]^4 * b_k[g], 1.0e-30)
            end
            st0.x_chem[:, k] .= (1.0e-4, 2.0e-3, 1.0e-10, 1.0e-14, 1.0e-4, 1.0e-5)
        end
        p_b = Residuals.eval_eos(st0.rho[6], st0.T[6], cfg_ref; x_chem = view(st0.x_chem, :, 6), Y_nuc = view(st0.Y_nuc, :, 6))[1]
        bc_s = BoundarySpec(inner_kind = :wall, outer_kind = :constant_p, p_outer = p_b,
                            rad_inner = :reflect, rad_outer = :cmb, T_rad_outer = cfg_ref.radiation.t_cmb)
        L_s = EqLayout(cfg_ref)
        st_a = copy(st0); nk_a = NKWorkspace(L_s.neqn, 7; max_gmres = 25)
        st_b = copy(st0); nk_b = NKWorkspace(L_s.neqn, 7; max_gmres = 25)
        res_a = advance_step!(st_a, nk_a, cfg_ref,  bc_s, L_s)
        res_b = advance_step!(st_b, nk_b, cfg_fast, bc_s, L_s)
        @test res_a.ok && res_b.ok
        @test nk_b.penta.npass == L_s.ny
        @test nk_b.n_band_assem <= nk_a.n_band_assem
        @test isapprox(st_b.rho, st_a.rho; rtol = 1.0e-7)
        @test isapprox(st_b.T,   st_a.T;   rtol = 1.0e-7)
        @test isapprox(st_b.E,   st_a.E;   rtol = 1.0e-6)

        # (e) IEEE-754 Float64 underflow_guard on x_chem in apply_update! (prevents trace x_He++ / x_H2 rounding to 0.0 -> Inf trial merit)
        st_uf = copy(st0)
        st_uf.x_chem[Titan.PrimordialNet.I_HEPP, 3] = 3.166e-208
        sc_uf = Residuals.compute_scales(st_uf, cfg_fast)
        δ_uf  = zeros(Float64, L_s.neqn * 7)
        δ_uf[(3 - 1) * L_s.neqn + Residuals.idx_x(L_s, Titan.PrimordialNet.I_HEPP)] = -1.0e166
        st_uf240 = copy(st_uf); Residuals.apply_update!(st_uf240, δ_uf, sc_uf, L_s; underflow_guard = 1.0e-240)
        st_uf250 = copy(st_uf); Residuals.apply_update!(st_uf250, δ_uf, sc_uf, L_s; underflow_guard = 1.0e-250)
        st_uf260 = copy(st_uf); Residuals.apply_update!(st_uf260, δ_uf, sc_uf, L_s; underflow_guard = 1.0e-260)
        @test st_uf250.x_chem[Titan.PrimordialNet.I_HEPP, 3] == 1.0e-250
        @test all(>(0.0), st_uf250.x_chem)
        @test st_uf240.x_chem[Titan.PrimordialNet.I_HP, 3] === st_uf250.x_chem[Titan.PrimordialNet.I_HP, 3]
        @test st_uf260.x_chem[Titan.PrimordialNet.I_H2, 3] === st_uf250.x_chem[Titan.PrimordialNet.I_H2, 3]

        # (f) Wave-6 Bank+85 cross-stage band reuse & sub-percent-Mach TDC w active-set error scale
        @test nk_b.have_saved_band
        @test isapprox(nk_b.saved_theta_dt, Trbdf2.C2 * res_b.dt_used; rtol = 1.0e-12)
        st_e0 = copy(st_b); st_eg = copy(st_b); st_e1 = copy(st_b)
        st_e0.w[3] = 5.0; st_eg.w[3] = 1.2; st_e1.w[3] = 0.0   # ~3e-5 c_s dying eddy crossing w = 0
        @test Trbdf2.estimate_error(st_e0, st_eg, st_e1, cfg_fast) < 1.0

        # (g) Hydrostatic-safe Lagrangian physical timestep cap (_lagrangian_dt_phys):
        #     - Inf in :eulerian / :adaptive ALE modes
        #     - Inf in static or expanding hydrostatic stellar interiors (never throttles big stars!)
        #     - Exact c_vol * min(V / (-dV/dt), dr / (u1 - u2)) on compressing :lagrangian zones
        cfg_eul = TitanConfig(mesh = MeshConfig(geometry = :spherical, mode = :eulerian, regular_centre = true),
                              hydro = cfg_fast.hydro, radiation = cfg_fast.radiation,
                              microphysics = cfg_fast.microphysics, convection = cfg_fast.convection,
                              solver = cfg_fast.solver)
        cfg_ale = TitanConfig(mesh = MeshConfig(geometry = :spherical, mode = :adaptive, regular_centre = true),
                              hydro = cfg_fast.hydro, radiation = cfg_fast.radiation,
                              microphysics = cfg_fast.microphysics, convection = cfg_fast.convection,
                              solver = cfg_fast.solver)
        st_hs = copy(st0)
        fill!(st_hs.u, 0.0)
        @test Trbdf2._lagrangian_dt_phys(st_hs, cfg_fast, bc_s) == Inf   # hydrostatic star (u = 0)
        st_hs.u .= [0.0, 1.0e3, 2.0e3, 3.0e3, 4.0e3, 5.0e3, 6.0e3]
        @test Trbdf2._lagrangian_dt_phys(st_hs, cfg_fast, bc_s) == Inf   # expanding star (dV/dt > 0)
        st_comp = copy(st0)
        for j in 1:7
            st_comp.u[j] = -1.0e5 * (st_comp.r[j] / st_comp.r[7])        # homologous spherical infall u = -H r
        end
        @test Trbdf2._lagrangian_dt_phys(st_comp, cfg_eul, bc_s) == Inf  # disabled in :eulerian
        @test Trbdf2._lagrangian_dt_phys(st_comp, cfg_ale, bc_s) == Inf  # disabled in :adaptive ALE
        # For homologous spherical infall u(r) = -(r / t0), -dV/dt = 3 V / t0 -> V / (-dV/dt) = t0 / 3
        t0_hom = st_comp.r[7] / 1.0e5
        @test isapprox(Trbdf2._lagrangian_dt_phys(st_comp, cfg_fast, bc_s),
                       Trbdf2.LAGRANGIAN_CVOL * (t0_hom / 3.0); rtol = 1.0e-12)
    end

end
