using Test
using LinearAlgebra
using ForwardDiff
using Titan
using Titan.Constants
using Titan.Config
using Titan.State
using Titan.FreeEnergyEOS
using Titan.PrimordialNet
using Titan.NucNet
using Titan.Residuals
using Titan.NewtonKrylov
using Titan.Trbdf2

const FE_U = Titan.FreeEnergyEOS
const NN_U = Titan.NucNet

# ------------------------------------------------------------------------------------------------
# Helpers
# ------------------------------------------------------------------------------------------------
"""NucNet abundance vector of H/He + solar-scaled C:N:O (mass fractions 0.20:0.06:0.74 of `Z`) with
`X = 0.75 (1-Z)`, `Y = 0.25 (1-Z)`. Entries that are absent are exactly 0 (`trace` = fill value for Z > 2)."""
function _ynuc_mix(Z; trace = 0.0)
    Y = zeros(NN_U.NS)
    Y[NN_U.I_P]   = 0.75 * (1 - Z) / NN_U.AA[NN_U.I_P]
    Y[NN_U.I_HE4] = 0.25 * (1 - Z) / NN_U.AA[NN_U.I_HE4]
    Y[NN_U.I_C12] = Z * 0.20 / 12.0
    Y[NN_U.I_N14] = Z * 0.06 / 14.0
    Y[NN_U.I_O16] = Z * 0.74 / 16.0
    if trace > 0.0
        for i in 1:NN_U.NS
            NN_U.ZZ[i] > 2.5 && Y[i] == 0.0 && (Y[i] = trace)
        end
    end
    return Y
end

_cfg_coupled(Z) = TitanConfig(microphysics = MicrophysicsConfig(
    eos = :free_energy, kinetics = :primordial_coupled,
    x_primordial = 0.75 * (1 - Z), y_primordial = 0.25 * (1 - Z),
    include_deuterium = false, include_nucnet = false))

_rel(a, b) = abs(a - b) / max(abs(b), 1e-300)

@testset "Unified EOS: metals in :primordial_coupled, EOS failure = step rejection" begin

    # ==========================================================================
    # A1. Metals in the coupled non-LTE path (same FreeEnergyEOS metal model)
    # ==========================================================================
    @testset "A1a. Z = 0 is untouched (exact ===, trace metals ~ 1e-9)" begin
        x = [0.3, 1e-3, 0.05, 1e-6]
        cfg0 = _cfg_coupled(0.0)
        for (ρ, T) in ((1e-8, 1.2e4), (1e-6, 1e4), (1e-3, 2e4), (1e-2, 6e4))
            ref = eval_eos(ρ, T, cfg0; x_chem = x)
            # NucNet vector with exactly zero metals takes the identical code path: bit-identical
            @test eval_eos(ρ, T, cfg0; Y_nuc = _ynuc_mix(0.0), x_chem = x) === ref
            # 1e-30 trace in all 14 metals (the NucNet floor): metals active, solution unchanged to 1e-9
            tr = eval_eos(ρ, T, cfg0; Y_nuc = _ynuc_mix(0.0; trace = 1e-30), x_chem = x)
            @test _rel(tr[1], ref[1]) < 1e-9
            @test _rel(tr[2], ref[2]) < 1e-9
        end
    end

    @testset "A1b. finite P, e, n_e and continuity Z -> 0 (cfg Z and NucNet Z)" begin
        x = [0.3, 1e-3, 0.05, 1e-6]
        cfg0 = _cfg_coupled(0.0)
        for (ρ, T) in ((1e-8, 1.2e4), (1e-6, 1e4), (1e-3, 2e4), (1e-2, 6e4), (1.0, 3e4))
            p0, u0, _ = eval_eos(ρ, T, cfg0; x_chem = x)
            for Z in (1e-8, 1e-4, 0.02)
                cfg = _cfg_coupled(Z)
                for kw in ((;), (; Y_nuc = _ynuc_mix(Z)))      # metals from cfg Z = 1-X-Y, resp. from NucNet
                    p, u, cs = eval_eos(ρ, T, cfg; x_chem = x, kw...)
                    @test isfinite(p) && isfinite(u) && isfinite(cs) && p > 0
                end
                # n_e = kinetic + metal electrons (finite, >= kinetic)
                d = species_densities(ρ, 0.75 * (1 - Z), 0.25 * (1 - Z), x[1], x[2], x[3], x[4])
                hi = metal_ions_fixed_hhe(ρ, T, d.nH2, d.nH, d.nHp, d.nHe, d.nHep, d.nHepp, d.ne,
                                          metal_comp_from_z(ρ, Z))
                @test isfinite(d.ne + hi.ne_I) && hi.ne_I >= 0
                if Z == 1e-8
                    p, u, _ = eval_eos(ρ, T, cfg; x_chem = x)
                    @test _rel(p, p0) < 1e-7
                    @test _rel(u, u0) < 1e-7
                end
            end
        end
    end

    @testset "A1c. LTE limit: kinetic species at their Saha values reproduce the LTE EOS" begin
        for Z in (1e-4, 0.02), (ρ, T) in ((1e-8, 1.2e4), (1e-3, 2e4), (1.0, 3e4), (1e-2, 6e4))
            X = 0.75 * (1 - Z); Yh = 0.25 * (1 - Z)
            comp = FE_U._comp_from_xyz(ρ, X, Yh, Z)
            eq = FE_U.equilibrate_comp(ρ, T, comp)
            @test eq.ok
            x = [eq.nHp / comp.nH_tot, 2 * eq.nH2 / comp.nH_tot, eq.nHep / comp.nHe_tot, eq.nHepp / comp.nHe_tot]
            d = species_densities(ρ, X, Yh, x...)
            hi = metal_ions_fixed_hhe(ρ, T, d.nH2, d.nH, d.nHp, d.nHe, d.nHep, d.nHepp, d.ne, metal_comp_from_z(ρ, Z))
            # (i) metal block alone: stage moments equal the LTE ones
            @test maximum(_rel(getfield(hi, f), getfield(eq.hi, f))
                          for f in (:n_I_ion, :ne_I, :S53_I, :v_ub_I, :e_ion_I)) <= 1e-8
            # (ii) (P, e) with those moments and the Saha H/He state equal eos_lte (same f_total)
            u_h, p_h = eos_nonlte_dens(ρ, T, d.nH2, d.nH, d.nHp, d.nHe, d.nHep, d.nHepp; hi)
            lte = eos_lte(ρ, T; X, Y = Yh, Z)
            @test _rel(p_h, lte.P) <= 1e-8
            @test _rel(u_h, lte.e) <= 1e-8
        end
        # (iii) full coupled path (CR atom + metals): at ρ = 1 g/cc, T = 3e4 K the CR atom is in LTE
        # (Z = 0 identity) so the whole path equals the LTE EOS. At lower density the residual difference is
        # the Z = 0 CR-atom/LTE difference, independent of the metals (labelled self-consistency, not asserted).
        for Z in (1e-4, 0.02)
            ρ, T = 1.0, 3e4
            X = 0.75 * (1 - Z); Yh = 0.25 * (1 - Z)
            comp = FE_U._comp_from_xyz(ρ, X, Yh, Z)
            eq = FE_U.equilibrate_comp(ρ, T, comp)
            x = [eq.nHp / comp.nH_tot, 2 * eq.nH2 / comp.nH_tot, eq.nHep / comp.nHe_tot, eq.nHepp / comp.nHe_tot]
            p, u, _ = eval_eos(ρ, T, _cfg_coupled(Z); x_chem = x)
            lte = eos_lte(ρ, T; X, Y = Yh, Z)
            @test _rel(p, lte.P) <= 1e-8
            @test _rel(u, lte.e) <= 1e-8
        end
    end

    @testset "A1d. ForwardDiff through the coupled metal path = finite differences (IFT lift)" begin
        Z = 0.02
        cfg = _cfg_coupled(Z)
        for kw in ((;), (; Y_nuc = _ynuc_mix(Z))), (ρ, T) in ((1e-6, 1e4), (1e-3, 2e4))
            f(v) = collect(eval_eos(v[1], v[2], cfg; x_chem = v[3:6], kw...)[1:2])
            v0 = [ρ, T, 0.3, 0.02, 0.05, 0.02]
            Jad = ForwardDiff.jacobian(f, v0)
            for j in 1:6
                # 4th-order central difference with a relative step well above the 1e-12 metal-solve noise
                h = 1e-3 * v0[j]
                fd(s) = (w = copy(v0); w[j] += s * h; f(w))
                g = (8 .* (fd(1) .- fd(-1)) .- (fd(2) .- fd(-2))) ./ (12h)
                @test isapprox(Jad[:, j], g; rtol = 1e-6, atol = 1e-10 * maximum(abs, g))
            end
        end
    end

    @testset "A1e. nkcheck on a Z = 0.02 coupled state" begin
        Z = 0.02
        cfg = TitanConfig(mesh = MeshConfig(geometry = :planar, mode = :eulerian, regular_centre = false),
            hydro = HydroConfig(gravity = :none), radiation = RadiationConfig(enabled = false),
            microphysics = MicrophysicsConfig(eos = :free_energy, opacity = :multigroup_primordial,
                kinetics = :primordial_coupled, include_deuterium = false, include_h2_ali = false,
                include_nucnet = false, include_neutrinos = false,
                x_primordial = 0.75 * (1 - Z), y_primordial = 0.25 * (1 - Z)),
            convection = ConvectionConfig(enabled = false))
        nz = 4
        st = SimState(nz, cfg; nnuc = NN_U.NS)
        st.r .= collect(range(0.0, 1e12; length = nz + 1)); st.rho .= 1e-8
        # off the published-fit discontinuities (6000 / 8000 K) and u != 0 (upwind switch)
        st.T .= [2.2e4, 1.4e4, 8123.4, 6234.5]
        st.u .= 1e3 .* [1.0, 1.5, 2.2, 3.0, 4.0]
        st.m .= [0.0; cumsum(st.rho .* diff(st.r))]
        st.x_chem[PrimordialNet.I_HP, :] .= [0.4, 0.1, 0.05, 0.02]
        st.x_chem[PrimordialNet.I_H2, :] .= 1e-3
        st.x_chem[PrimordialNet.I_HEP, :] .= 1e-4; st.x_chem[PrimordialNet.I_HEPP, :] .= 1e-8
        for k in 1:nz; st.Y_nuc[:, k] .= _ynuc_mix(Z; trace = 1e-30); end
        bc = BoundarySpec(inner_kind = :wall, outer_kind = :wall, rad_inner = :reflect, rad_outer = :reflect)
        old = build_old_stage(st, cfg)
        chk = nkcheck(st, old, cfg, bc, 1e2, 1.0)
        @info "Z = 0.02 coupled nkcheck" chk.max_rel_err chk.ad_repeat_err chk.two_dec_err chk.plateau_ok
        @test chk.ad_repeat_err == 0.0
        @test chk.max_rel_err < 1.5e-6
        @test all(chk.per_eq_max .< 1.5e-6)
        @test chk.plateau_ok
    end

    # ==========================================================================
    # A2. EOS non-convergence is a typed exception and a step rejection
    # ==========================================================================
    @testset "A2a. EOSConvergenceError is thrown for non-convergence, ErrorException for config errors" begin
        Y = _ynuc_mix(0.0; trace = 1e-30)
        # cold, dense H/He (rho = 1e8 g/cc, 1e3 K): outside the convergence domain of the equilibrium solve
        @test_throws EOSConvergenceError eos_lte_nuc(1e8, 1e3, Y, NN_U.ZZ, NN_U.AA)
        @test_throws EOSConvergenceError precomp_eos_lte_nuc(1e8, 1e3, Y, NN_U.ZZ, NN_U.AA)
        @test_throws EOSConvergenceError eos_lte_up(1e8, 1e3, 0.75, 0.25, 0.0)
        e = try eos_lte_nuc(1e8, 1e3, Y, NN_U.ZZ, NN_U.AA); nothing catch err; err end
        @test e isa EOSConvergenceError && e.ρ == 1e8 && e.T == 1e3 && e.rnorm > 0
        @test occursin("EOSConvergenceError", sprint(showerror, e))
        # ForwardDiff lifts see the same typed exception
        @test_throws EOSConvergenceError ForwardDiff.derivative(r -> eos_lte_nuc(r, 1e3, Y, NN_U.ZZ, NN_U.AA)[2], 1e8)
        # configuration errors keep their type
        @test_throws ErrorException eos_lte_nuc(1e-4, 1e5, [0.05], [9.0], [19.0])      # unsupported metal
        @test !(EOSConvergenceError <: ErrorException)
    end

    @testset "A2b. forced EOS failure inside the Newton solves rejects the step; the run continues" begin
        cfg = TitanConfig(mesh = MeshConfig(geometry = :planar, mode = :lagrangian, regular_centre = false),
            hydro = HydroConfig(gravity = :none), radiation = RadiationConfig(enabled = false),
            microphysics = MicrophysicsConfig(eos = :free_energy, opacity = :constant, kinetics = :lte,
                include_deuterium = false, include_h2_ali = false, include_nucnet = false,
                include_neutrinos = false),
            convection = ConvectionConfig(enabled = false),
            solver = SolverConfig(integrator = :trbdf2, dt_init = 1e2, dt_max = 1e2, dt_min = 1e-9,
                                  newton_tol = 1e-7, max_retries = 5))
        nz = 4
        st = SimState(nz, cfg; nnuc = NN_U.NS)
        st.r .= collect(range(0.0, 1e9; length = nz + 1)); st.rho .= 1e-4; st.T .= 1e4
        for k in 1:nz; st.Y_nuc[:, k] .= _ynuc_mix(0.0; trace = 1e-30); end
        st.m .= [0.0; cumsum(st.rho .* diff(st.r))]
        st.dt_next = 1e2
        L = EqLayout(cfg); nk = NKWorkspace(L.neqn, nz + 1; max_gmres = 30)
        bc_ok  = BoundarySpec(inner_kind = :wall, outer_kind = :wall, rad_inner = :reflect, rad_outer = :reflect)
        # Test-only fault injection through an existing boundary input: the inflow state (rho, T) of the outer
        # boundary is evaluated by the EOS in every residual; (1e8 g/cc, 1e3 K) is outside its convergence domain.
        bc_bad = BoundarySpec(inner_kind = :wall, outer_kind = :inflow, rho_outer = 1e8, T_outer = 1e3,
                              rad_inner = :reflect, rad_outer = :reflect)

        st0 = copy(st)
        res = advance_step!(st, nk, cfg, bc_bad, L)          # must not throw
        @test !res.ok
        @test res.mode === :max_retries
        @test st.ctrl.n_reject_newton == cfg.solver.max_retries      # every attempt went through the rejection path
        @test st.step == st0.step && st.time == st0.time              # no partial advance
        @test st.rho == st0.rho && st.T == st0.T && st.r == st0.r     # rolled back exactly
        @test res.dt_used <= st0.dt_next / 2^(cfg.solver.max_retries - 1) * (1 + 1e-12)   # dt was cut each time

        # same state and workspace, healthy boundary: the step is accepted (the run continues)
        st.ctrl.n_reject_newton = 0
        res2 = advance_step!(st, nk, cfg, bc_ok, L)
        @test res2.ok
        @test st.step == st0.step + 1 && st.time > 0
        @test all(isfinite, st.rho) && all(isfinite, st.T)
    end
end

include("ion_lanes.jl")
