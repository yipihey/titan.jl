using Test
using LinearAlgebra
using Printf
using ForwardDiff
using Titan
using Titan.Constants
using Titan.BlockSolver
using Titan.MeshMotion
using Titan.Gravity
using Titan.BezierVEF
using Titan.MultigroupRad
using Titan.Residuals
using Titan.EnergyLedger
using Titan.NewtonKrylov
using Titan.Trbdf2
using Titan.Driver

# Helper: build a uniform or smooth spherical test state for nkcheck / RHD tests
function _make_spherical_rad_state(nz::Int, cfg::TitanConfig; r_in = 1e11, r_out = 1e13, T0 = 5000.0)
    st = SimState(nz, cfg)
    st.r .= exp.(range(log(r_in), log(r_out); length = nz + 1))
    st.r[1] = cfg.mesh.regular_centre ? 0.0 : r_in
    ng = st.ngroups
    b_g = zeros(Float64, ng)
    for k in 1:nz
        rc = 0.5 * (st.r[k] + st.r[k + 1])
        st.rho[k] = 1e-10 * (r_out / rc)^1.5
        st.T[k]   = T0 * (r_out / rc)^0.4
        if ng > 0
            planck_group_fracs!(b_g, st.T[k], ng, cfg.radiation.edges_ev)
            for g in 1:ng
                st.E[g, k] = max(A_RAD * st.T[k]^4 * b_g[g], 1e-30)
            end
        end
    end
    st.m[1] = cfg.mesh.inner_mass
    for k in 1:nz
        dV = zone_volume(st.r[k], st.r[k + 1], true)
        st.m[k + 1] = st.m[k] + st.rho[k] * dV
    end
    for j in 2:(nz + 1)
        st.u[j] = -1e5 * (st.r[j] / r_out)^0.5
        for g in 1:ng
            st.F[g, j] = 1e-2 * C_LIGHT * st.E[g, min(j, nz)]
        end
    end
    return st
end

# Reference 1D Sod exact Riemann solver (Toro 2009) for verification
include(joinpath(@__DIR__, "_sod_exact.jl"))

@testset "Titan.jl v2 — Phase 1 Implicit RHD Core" begin
    @testset "1. BlockSolver Ruiz-equilibrated pentadiagonal LU" begin
        for (neqn, nb) in ((5, 12), (17, 10))
            n = neqn * nb
            E = ntuple(_ -> zeros(neqn, neqn, nb), 5)
            A_full = zeros(n, n)
            # Construct ill-conditioned (1e12 row/col scaling) diagonally-dominant block-pentadiagonal matrix
            for kb in 1:nb
                rscale = 10.0^((kb % 5) * 3 - 6)
                for o in -2:2
                    cb = kb + o
                    (1 <= cb <= nb) || continue
                    cscale = 10.0^((cb % 4) * 2 - 4)
                    for i in 1:neqn, j in 1:neqn
                        val = (o == 0 && i == j) ? 10.0 : 0.1 * sin(1.7 * i + 2.3 * j + 0.9 * kb + o)
                        E[o + 3][i, j, kb] = val * rscale * cscale
                        A_full[(kb - 1) * neqn + i, (cb - 1) * neqn + j] = E[o + 3][i, j, kb]
                    end
                end
            end
            x_true = [cos(0.3 * i) for i in 1:n]
            b = A_full * x_true
            S = PentaSolver(neqn, nb)
            @test factorize!(S, E)
            x_sol = zeros(n)
            solve!(x_sol, S, b)
            @test norm(x_sol - x_true) / norm(x_true) < 1e-11
            @test norm(S.dr .* (A_full * x_sol - b)) / norm(S.dr .* b) < 1e-14
        end
    end

    @testset "2. MultigroupRad Planck fractions & BezierVEF" begin
        edges = collect(DEFAULT_MG6_EDGES_EV)
        b = zeros(6)
        for Tgas in (50.0, 500.0, 3000.0, 1.5e4, 1e5, 1e7)
            planck_group_fracs!(b, Tgas, 6, edges)
            @test isapprox(sum(b), 1.0; atol = 1e-14)
            @test all(>=(0.0), b)
        end
        # ForwardDiff derivative of planck_tail vs central FD
        for x in (0.1, 1.5, 2.0, 5.0, 20.0)
            ad = ForwardDiff.derivative(planck_tail, x)
            fd = (planck_tail(x + 1e-6) - planck_tail(x - 1e-6)) / 2e-6
            @test isapprox(ad, fd; rtol = 1e-7)
        end

        # BezierVEF isotropic equilibrium check: uniform S = 1, I_out = 1 => f = 1/3, h = 0
        for sph in (false, true)
            nz = 12
            r = sph ? collect(range(0.0, 1e12; length = nz + 1)) : collect(range(0.0, 1.0; length = nz + 1))
            chi = fill(sph ? 1e-10 : 10.0, nz)
            sf  = fill(1.0, nz)
            f_e = zeros(nz); h_e = zeros(nz + 1)
            bezier_eddfac!(f_e, h_e, r, chi, sf; I_in = 1.0, I_out = 1.0, inner_reflect = true, spherical = sph)
            @test maximum(abs.(f_e .- 1/3)) < 1e-12
            @test maximum(abs.(h_e)) < 1e-12
        end
    end

    @testset "3. Hard CI Gate 1: Per-equation NKCHECK < 1e-6 (zero exemptions)" begin
        # 3a. Planar Lagrangian hydro
        cfg_h = TitanConfig(
            mesh         = MeshConfig(geometry = :planar, mode = :lagrangian, regular_centre = false),
            hydro        = HydroConfig(gravity = :none),
            radiation    = RadiationConfig(enabled = false),
            microphysics = MicrophysicsConfig(eos = :ideal, gamma_ideal = 1.4, kinetics = :none,
                                              include_deuterium = false, include_h2_ali = false,
                                              include_nucnet = false, include_neutrinos = false),
            convection   = ConvectionConfig(enabled = false),
        )
        st_h = SimState(12, cfg_h)
        st_h.r .= collect(range(0.0, 1.0; length = 13))
        st_h.rho .= [1.0 + 0.2 * sin(k) for k in 1:12]
        st_h.T   .= [1e-4 * (1.0 + 0.3 * cos(k)) for k in 1:12]
        st_h.u   .= [0.0; [0.1 * sin(j) for j in 2:12]; 0.0]
        st_h.m   .= [0.0; cumsum(st_h.rho .* diff(st_h.r))]
        bc_h = BoundarySpec(inner_kind = :wall, outer_kind = :wall)
        old_h = build_old_stage(st_h, cfg_h)
        # Perturb trial state slightly so time derivatives & AV are active
        st_h.rho .*= 1.02; st_h.T .*= 0.99; st_h.u[2:12] .-= 0.05
        chk_h = nkcheck(st_h, old_h, cfg_h, bc_h, 1e-2, 0.5)
        @test chk_h.max_rel_err < 1e-6

        # 3b. Spherical Eulerian N=1 grey RHD with Newtonian gravity + Bézier VEF + SLABFLUX + FLUXTIE
        cfg_g1 = TitanConfig(
            mesh         = MeshConfig(geometry = :spherical, mode = :eulerian, regular_centre = true),
            hydro        = HydroConfig(gravity = :newtonian),
            radiation    = RadiationConfig(enabled = true, ngroups = 1, edges_ev = Float64[],
                                           t_cmb = 54.5, slab_flux = true, flux_tie_lo = 0.1, flux_tie_hi = 1.0),
            microphysics = MicrophysicsConfig(eos = :ideal, opacity = :constant, kappa_const = 0.4,
                                              kappa_scat_frac = 0.3, kinetics = :none,
                                              include_deuterium = false, include_h2_ali = false,
                                              include_nucnet = false, include_neutrinos = false),
            convection   = ConvectionConfig(enabled = false),
        )
        st_g1 = _make_spherical_rad_state(12, cfg_g1)
        # AV (proto AVTENSION = 0) is C0 but not C1 at dudr = 0: with regular centre, dudr_1 = -u_1/r_2 is identically 0 at u_1 = 0,
        # a kink for the J·v check when div_1 < 0 (AD takes one side).  nkcheck only evaluates the residual, so the state is placed
        # on the smooth side (u_1 > 0, dudr_1 < 0), as the Newton iterate would not be exactly on the kink either.
        st_g1.u[1] = 0.05 * abs(st_g1.u[2])
        old_g1 = build_old_stage(st_g1, cfg_g1)
        st_g1.rho .*= 1.01; st_g1.T .*= 1.005; st_g1.E .*= 0.995
        bc_g = BoundarySpec(inner_kind = :wall, outer_kind = :wall, rad_inner = :reflect, rad_outer = :cmb)
        chk_g1 = nkcheck(st_g1, old_g1, cfg_g1, bc_g, 1e4, 0.5)
        @test chk_g1.max_rel_err < 1e-6

        # 3c. Spherical Eulerian N=6 multigroup RHD + TOV/1PN GR_CORR + Bézier VEF + SLABFLUX + FLUXTIE
        cfg_g6 = TitanConfig(
            mesh         = MeshConfig(geometry = :spherical, mode = :eulerian, regular_centre = true),
            hydro        = HydroConfig(gravity = :tov_1pn),
            radiation    = RadiationConfig(enabled = true, ngroups = 6, t_cmb = 54.5,
                                           slab_flux = true, flux_tie_lo = 0.1, flux_tie_hi = 1.0),
            microphysics = MicrophysicsConfig(eos = :ideal, opacity = :constant, kappa_const = 0.4,
                                              kappa_scat_frac = 0.3, kinetics = :none,
                                              include_deuterium = false, include_h2_ali = false,
                                              include_nucnet = false, include_neutrinos = false),
            convection   = ConvectionConfig(enabled = false),
        )
        st_g6 = _make_spherical_rad_state(10, cfg_g6; r_in = 1e10, r_out = 1e12, T0 = 2e4)
        st_g6.u[1] = 0.05 * abs(st_g6.u[2])           # off the dudr_1 = 0 kink, see 3b
        old_g6 = build_old_stage(st_g6, cfg_g6)
        st_g6.rho .*= 1.01; st_g6.T .*= 1.005; st_g6.E .*= 0.995
        chk_g6 = nkcheck(st_g6, old_g6, cfg_g6, bc_g, 1e3, 0.5)
        @test chk_g6.max_rel_err < 1e-6
    end

    @testset "4. SOD Shock Tube: accuracy, machine-precision energy conservation & HDF5 restart bit-identity" begin
        # Dimensionless units via μ = K_BOLTZ / M_H so R_gas = 1 (p = ρ T, e = T/(γ-1))
        nz = 100
        γ = 1.4
        μ_unit = K_BOLTZ / M_H
        cfg = TitanConfig(
            mesh         = MeshConfig(geometry = :planar, mode = :lagrangian, regular_centre = false),
            hydro        = HydroConfig(gravity = :none),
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
            p0        = xc < 0.5 ? 1.0 : 0.1
            st.T[k]   = p0 / st.rho[k]
        end
        st.m .= [0.0; cumsum(st.rho .* diff(st.r))]
        bc = BoundarySpec(inner_kind = :wall, outer_kind = :wall)

        E0 = energy_snapshot(st, cfg).E_tot
        st_restart_base = copy(st)

        reason, nsteps = run!(st, cfg, bc)
        @test reason == :t_stop
        @test nsteps < 500
        E1 = energy_snapshot(st, cfg).E_tot
        # Compatible internal-energy row conserves total energy to machine precision!
        @test abs(E1 - E0) / E0 < 1e-11

        # Compare L1 error against exact Riemann solution
        dx = diff(st.r)
        xc = 0.5 .* (st.r[1:end-1] .+ st.r[2:end])
        rho_ex = [_sod_exact(x, st.time)[1] for x in xc]
        p_ex   = [_sod_exact(x, st.time)[3] for x in xc]
        p_num  = [ideal_eos(st.rho[k], st.T[k], cfg)[1] for k in 1:nz]
        l1_rho = sum(abs.(st.rho .- rho_ex) .* dx) / sum(rho_ex .* dx)
        l1_p   = sum(abs.(p_num .- p_ex) .* dx) / sum(p_ex .* dx)
        @test l1_rho < 0.03
        @test l1_p   < 0.03

        # Hard CI Gate 3: Exact HDF5 restart bit-identity (10 steps straight vs 5 + HDF5 + 5)
        cfg10 = TitanConfig(
            mesh = cfg.mesh, hydro = cfg.hydro, radiation = cfg.radiation,
            microphysics = cfg.microphysics, convection = cfg.convection,
            solver = SolverConfig(integrator = :trbdf2, dt_init = 2e-3, dt_min = 1e-6,
                                  dt_max = 1e-2, t_stop = 10.0, max_steps = 10,
                                  newton_tol = 1e-9, dterr_rtol = 0.02, use_krylov = true),
        )
        cfg5 = TitanConfig(
            mesh = cfg.mesh, hydro = cfg.hydro, radiation = cfg.radiation,
            microphysics = cfg.microphysics, convection = cfg.convection,
            solver = SolverConfig(integrator = :trbdf2, dt_init = 2e-3, dt_min = 1e-6,
                                  dt_max = 1e-2, t_stop = 10.0, max_steps = 5,
                                  newton_tol = 1e-9, dterr_rtol = 0.02, use_krylov = true),
        )
        st_direct = copy(st_restart_base)
        run!(st_direct, cfg10, bc)

        st_a = copy(st_restart_base)
        run!(st_a, cfg5, bc)
        mktempdir() do dir
            ck = joinpath(dir, "sod_mid.h5")
            save_checkpoint(ck, st_a, cfg5)
            st_b, _ = load_checkpoint(ck)
            run!(st_b, cfg5, bc)
            @test isequal(st_direct, st_b)
        end
    end

    @testset "5. Spherical Noh High-Mach Shock & Exact Eulerian Energy Conservation" begin
        # 5a. Closed Eulerian box with nonzero velocity: exact ECOMPAT machine-precision conservation!
        let nz_b = 20, γ_b = 1.4, μ_u = K_BOLTZ / M_H
            cfg_b = TitanConfig(
                mesh         = MeshConfig(geometry = :planar, mode = :eulerian, regular_centre = false),
                hydro        = HydroConfig(gravity = :none, cq1 = 0.0, cq2 = 0.0),
                radiation    = RadiationConfig(enabled = false),
                microphysics = MicrophysicsConfig(eos = :ideal, gamma_ideal = γ_b, mu_ideal = μ_u,
                                                  kinetics = :none, include_deuterium = false,
                                                  include_h2_ali = false, include_nucnet = false,
                                                  include_neutrinos = false),
                convection   = ConvectionConfig(enabled = false),
                solver       = SolverConfig(integrator = :be, theta_be = 1.0, dt_init = 1e-2,
                                            max_steps = 1, newton_tol = 1e-12, use_krylov = false),
            )
            st_b = SimState(nz_b, cfg_b)
            st_b.r .= collect(range(0.0, 1.0; length = nz_b + 1))
            for k in 1:nz_b
                xc = 0.5 * (st_b.r[k] + st_b.r[k + 1])
                st_b.rho[k] = 1.0 + 0.5 * sin(2π * xc)
                st_b.T[k]   = 1.0 + 0.3 * cos(2π * xc)
            end
            for j in 2:nz_b; st_b.u[j] = 0.8 * sin(π * st_b.r[j]); end
            st_b.m .= [0.0; cumsum(st_b.rho .* diff(st_b.r))]
            st_b0 = copy(st_b)
            bc_b = BoundarySpec(inner_kind = :wall, outer_kind = :wall)
            L_b = EqLayout(cfg_b)
            nk_b = NKWorkspace(L_b.neqn, nz_b + 1)
            res_b = newton_solve!(st_b, build_old_stage(st_b0, cfg_b), nk_b, cfg_b, bc_b, L_b, 1e-2, 1.0)
            @test res_b.converged
            rep_b = check_step_energy(st_b0, st_b, cfg_b, bc_b, 1e-2, 1.0)
            @test rep_b.rel_imbalance < 1e-13
        end

        # 5b. Spherical Noh high-Mach shock (exact r_s = |u0| t / 3, ρ = 64 ρ0, T = T_RH)
        nz = 100
        γ = 5.0 / 3.0
        R = 1e10; RIN = 0.0; ρ0 = 1e-10; T0 = 0.1; u0 = -1e6   # wall at r = 0 (regular centre, as the analytic solution requires); T0 = 0.1 K: Mach ~ 110 at the shock, so the infinite-Mach reference holds (T0 = 10 K gives Mach ~ 11, rho 3.5 % off)
        tend = 0.6 * R / abs(u0)
        cfg = TitanConfig(
            mesh         = MeshConfig(geometry = :spherical, mode = :eulerian, regular_centre = true),
            hydro        = HydroConfig(gravity = :none),
            radiation    = RadiationConfig(enabled = false),
            microphysics = MicrophysicsConfig(eos = :ideal, gamma_ideal = γ, mu_ideal = 1.0,
                                              kinetics = :none, include_deuterium = false,
                                              include_h2_ali = false, include_nucnet = false,
                                              include_neutrinos = false),
            convection   = ConvectionConfig(enabled = false),
            solver       = SolverConfig(integrator = :trbdf2, dt_init = 0.5,
                                        dt_min = 1e-4, dt_max = 50.0, t_stop = tend,
                                        max_steps = 4000, newton_tol = 1e-6, dterr_rtol = 0.03,
                                        use_krylov = false),
        )
        st = SimState(nz, cfg)
        st.r .= collect(range(RIN, R; length = nz + 1))
        st.rho .= ρ0
        st.T   .= T0
        st.u   .= u0
        st.u[1] = 0.0
        st.m[1] = 0.0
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
        # shock position: interpolated rho = 32 rho0 crossing (zone-quantized rc[ish] is only good to ~1 zone/r_s = 5 %)
        rsh = ish < nz ? rc[ish] + (32.0 * ρ0 - st.rho[ish]) / (st.rho[ish + 1] - st.rho[ish]) * (rc[ish + 1] - rc[ish]) : rc[ish]
        @test abs(rsh / rs_exact - 1) <= 0.01
        T_rh = (γ - 1.0) * M_H * 0.5 * u0^2 / K_BOLTZ
        sel = findall(x -> 0.30 * rs_exact < x < 0.80 * rs_exact, rc)
        @test !isempty(sel)
        med_T = sort(st.T[sel] ./ T_rh)[(length(sel) + 1) ÷ 2]
        med_d = sort(st.rho[sel] ./ (64.0 * ρ0))[(length(sel) + 1) ÷ 2]
        @info "Noh 5b (T0 = 0.1 K, n = 100)" rsh_over_rs = rsh / rs_exact med_d med_T
        # The inner wall is at r = 0 (regular centre) because the analytic Noh solution requires it.  A finite RIN is a different
        # problem: flow onto a sphere, with a resolved hot low-density inner layer.
        # Production AV (av_zone = 2, cq2 = 1), T0 = 0.1 K, wall at r = 0, medians over 0.3-0.8 r_s, measured at n = 100 / 200 / 400 / 800:
        #   T/T_RH 1.129 / 1.062 / 1.031 / 1.015, rho/64rho0 0.999 / 0.998 / 0.997 / 0.999, r_s/r_exact (rho = 32 rho0 interp) 1.007 / 1.006 / 1.004 / 1.002.
        # The T excess over the plateau is a uniform over-pressure (P/P_ex = T/T_RH there), first order in dr (halves with n), plus the
        # wall-heating layer at the origin: rho/64rho0 at r/r_s = 0.1 is 0.76 / 0.88 / 0.93 / 0.96 and the zone-1 T/T_RH is
        # 1.80 / 1.73 / 1.58 / 1.56 for n = 100 / 200 / 400 / 800.  Bounds are the measured values plus a small margin.
        @test abs(med_d - 1) <= 0.01
        @test med_T - 1 <= 0.14
    end

    @testset "6. Ensman (1994) Radiative Shocks (SUBC & SUPC): N=1 vs N=6 equivalence & 6-group HDF5 restart" begin
        function run_ensman_v2(v_piston::Float64, t_stop::Float64, ng::Int; nz::Int = 80)
            γ = 5.0 / 3.0
            μ = 0.5 # Ensman (1994, ApJ 424, 275) & TITAN start08/start09: fully ionized H (μ = 0.5)
            ρ0 = 7.78e-10
            T0 = 10.0
            κ0 = 3.115e-10 / ρ0 # Ensman (1994): χ = ρ κ = 3.115e-10 cm⁻¹
            L_dom = 7.0e10
            edges = ng == 1 ? Float64[] : collect(DEFAULT_MG6_EDGES_EV)
            cfg = TitanConfig(
                mesh         = MeshConfig(geometry = :planar, mode = :lagrangian, regular_centre = false),
                hydro        = HydroConfig(gravity = :none),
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
            st.rho .= ρ0
            st.T   .= T0
            st.u   .= 0.0
            st.u[1] = v_piston
            st.m   .= [0.0; cumsum(st.rho .* diff(st.r))]
            bg = zeros(ng)
            planck_group_fracs!(bg, T0, ng, edges)
            for k in 1:nz, g in 1:ng
                st.E[g, k] = max(A_RAD * T0^4 * bg[g], 1e-200)
            end
            bc = BoundarySpec(inner_kind = :piston, outer_kind = :wall, u_inner = v_piston,
                              rad_inner = :reflect, rad_outer = :cmb, T_rad_outer = T0)
            return st, cfg, bc
        end

        # 6a. SUBC (6 km/s) in N=1 (grey) AND N=6 (6-group grey-equivalent)
        nz_e = 60
        st_sub1, cfg_sub1, bc_sub1 = run_ensman_v2(6e5, 3.8e4, 1; nz = nz_e)
        r1, _ = run!(st_sub1, cfg_sub1, bc_sub1)
        @test r1 == :t_stop

        st_sub6, cfg_sub6, bc_sub6 = run_ensman_v2(6e5, 3.8e4, 6; nz = nz_e)
        r6, _ = run!(st_sub6, cfg_sub6, bc_sub6)
        @test r6 == :t_stop

        # N=1 grey and N=6 grey-equivalent must agree in L1 norm (< 0.5% on T, rho; < 2% on E_rad ∝ T⁴)
        dm1 = st_sub1.rho .* diff(st_sub1.r)
        @test sum(abs.(st_sub1.T .- st_sub6.T) .* dm1) / sum(st_sub1.T .* dm1) < 5e-3
        @test sum(abs.(st_sub1.rho .- st_sub6.rho) .* dm1) / sum(st_sub1.rho .* dm1) < 5e-3
        Erad1 = vec(sum(st_sub1.E; dims = 1))
        Erad6 = vec(sum(st_sub6.E; dims = 1))
        @test sum(abs.(Erad1 .- Erad6) .* diff(st_sub1.r)) / sum(Erad1 .* diff(st_sub1.r)) < 2e-2

        # SUBC physics: Zel'dovich spike (T_sp > T_post), canonical T_post (~750 K), subcritical precursor (T_pre < 0.65 T_post)
        k_sp = argmax(st_sub1.T)
        T_sp = st_sub1.T[k_sp]
        T_post = sum(st_sub1.T[2:max(2, k_sp - 4)]) / max(1, k_sp - 5)
        k_pre = findfirst(k -> k > k_sp && st_sub1.rho[k] < 1.15 * 7.78e-10, 1:nz_e)
        @test k_pre !== nothing
        T_pre = st_sub1.T[k_pre]
        @test 650.0 < T_post < 900.0
        @test T_sp > T_post
        @test T_pre < 0.65 * T_post

        # 6b. SUPC (20 km/s) — supercritical radiative precursor (T_pre ≈ T_post)
        st_sup1, cfg_sup1, bc_sup1 = run_ensman_v2(20e5, 1.3e4, 1; nz = nz_e)
        rsup, _ = run!(st_sup1, cfg_sup1, bc_sup1)
        @test rsup == :t_stop
        k_sp2 = argmax(st_sup1.T)
        T_sp2 = st_sup1.T[k_sp2]
        T_post2 = sum(st_sup1.T[2:max(2, k_sp2 - 4)]) / max(1, k_sp2 - 5)
        k_pre2 = findfirst(k -> k > k_sp2 && st_sup1.rho[k] < 1.15 * 7.78e-10, 1:nz_e)
        @test k_pre2 !== nothing
        T_pre2 = st_sup1.T[k_pre2]
        @test 4000.0 < T_post2 < 5500.0
        @test T_sp2 > T_post2
        @test 0.70 < T_pre2 / T_post2 < 1.15

        # 6c. Hard CI Gate 3 on 6-group RHD: exact HDF5 restart bit-identity!
        st_mg0, cfg_mg, bc_mg = run_ensman_v2(6e5, 1e6, 6; nz = 24)
        cfg_mg6 = TitanConfig(
            mesh = cfg_mg.mesh, hydro = cfg_mg.hydro, radiation = cfg_mg.radiation,
            microphysics = cfg_mg.microphysics, convection = cfg_mg.convection,
            solver = SolverConfig(integrator = :trbdf2, dt_init = 100.0, dt_min = 1e-2,
                                  dt_max = 1000.0, t_stop = 1e6, max_steps = 6,
                                  newton_tol = 1e-7, dterr_rtol = 0.03, use_krylov = true),
        )
        cfg_mg3 = TitanConfig(
            mesh = cfg_mg.mesh, hydro = cfg_mg.hydro, radiation = cfg_mg.radiation,
            microphysics = cfg_mg.microphysics, convection = cfg_mg.convection,
            solver = SolverConfig(integrator = :trbdf2, dt_init = 100.0, dt_min = 1e-2,
                                  dt_max = 1000.0, t_stop = 1e6, max_steps = 3,
                                  newton_tol = 1e-7, dterr_rtol = 0.03, use_krylov = true),
        )
        st_dir = copy(st_mg0)
        run!(st_dir, cfg_mg6, bc_mg)

        st_p1 = copy(st_mg0)
        run!(st_p1, cfg_mg3, bc_mg)
        mktempdir() do dir
            ck = joinpath(dir, "mg6_mid.h5")
            save_checkpoint(ck, st_p1, cfg_mg3)
            st_p2, _ = load_checkpoint(ck)
            run!(st_p2, cfg_mg3, bc_mg)
            @test isequal(st_dir, st_p2)
        end
    end
end
