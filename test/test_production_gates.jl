# Production-configuration gates (V2_PRODUCTION_PLAN item D1): standalone, `include`-able.
#   D1  nkcheck (FD J.v vs AD J.v on every row) on the FULL production config at 3 states
#   D2  restart bit-identity over >= 50 steps (HDF5 checkpoint, fresh state + fresh NKWorkspace)
#   D3  Fischer-Burmeister smoothing continuation == exact solve (continuation is only a globalization)
#   D4  TR-BDF2 temporal order = 2 on a smooth radiative-relaxation problem
# D2 size: TITAN_GATES_D2_NZ (default 6: ~5.7 s/step) and TITAN_GATES_D2_STEPS (default 50; nz = 4 hits an escaping ArgumentError at step ~35).
# The 100-zone run costs ~55 s/step (~85 min for the 90 steps); run it with TITAN_GATES_D2_NZ=100 TITAN_GATES_ONLY=D2.
# TITAN_GATES_ONLY=D1|D2|D3|D4 selects one gate.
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
using Titan.MeshMotion
using Titan.MultigroupRad
using Titan.PrimordialNet
using Titan.Residuals
using Titan.NewtonKrylov
using Titan.Trbdf2
using Titan.H2Levels

include(joinpath(@__DIR__, "..", "benchmarks", "abn02_popiii.jl"))

const GATES_SCRATCH = get(ENV, "TITAN_GATES_SCRATCH", "/zpool/nvme/data/tabel_scratch/titan_popiii/v2prod/gates")
const GATES_ONLY = get(ENV, "TITAN_GATES_ONLY", "")
_gate_on(name) = isempty(GATES_ONLY) || GATES_ONLY == name
const PROD_TOML = joinpath(@__DIR__, "..", "configs", "popiii_default.toml")

"""Copy of a `@kwdef` config struct with fields replaced (robust to added fields)."""
_with(x::T; kw...) where {T} =
    T(; merge(NamedTuple{fieldnames(T)}(ntuple(i -> getfield(x, i), fieldcount(T))), NamedTuple(kw))...)

"""Production config (configs/popiii_default.toml) with the mesh replaced (all physics untouched)."""
function _prod_cfg(; mesh = nothing, solver = nothing)
    c = load_config(PROD_TOML)
    @assert c.radiation.ngroups == 6 && c.convection.enabled && c.microphysics.kinetics == :primordial_coupled
    @assert c.microphysics.include_deuterium && c.microphysics.include_h2_ali &&
            c.microphysics.include_nucnet && c.microphysics.include_neutrinos
    mesh === nothing || (c = _with(c; mesh = mesh))
    solver === nothing || (c = _with(c; solver = solver))
    return c
end

# ---- State builders --------------------------------------------------------------------------------------
function _polytrope(nz::Int, M_tot::Float64, R_star::Float64, n_poly::Float64,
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

"""(i) ABN02 IC (data/abn02_red_fig2.csv, z = 19 halo) with the full production physics, `nsteps` accepted steps."""
function _state_abn02(; nz = 100, nsteps = 0)
    prob = build_abn02_state(; nz, include_dm = true, include_convection = true, include_h2_ali = true,
                             include_nucnet = true, include_neutrinos = true,
                             integrator = :trbdf2, dt_init = 2.0e6, newton_tol = 1.0e-6)
    st, cfg, bc = prob.st, prob.cfg, prob.bc
    L = EqLayout(cfg)
    nk = NKWorkspace(L.neqn, nz + 1; max_gmres = cfg.solver.gmres_max_iter)
    for _ in 1:nsteps
        @assert advance_step!(st, nk, cfg, bc, L).ok
    end
    return st, cfg, bc
end

"""
(ii) Hydrostatic 10 Msun, 50 Rsun, n = 1.5 (fully convective, protostar-like) polytrope (TDC `w > 0` active
(away from the (w, F) = (0, 0) Fischer-Burmeister corner), full production physics, fully ionized H/He.
"""
function _state_star(; nz = 100, w_core = 3.0e4, M = 10.0 * M_SUN, R = 50.0 * R_SUN, n_poly = 1.5)
    mesh = MeshConfig(geometry = :spherical, mode = :lagrangian, regular_centre = true)
    cfg = _prod_cfg(; mesh)
    # T(rho) inversion uses the ZAMS-test EOS settings; the state is then re-hosted in the production config.
    cfg_z = TitanConfig(mesh = mesh, hydro = HydroConfig(gravity = :newtonian, av_coeff = 0.5),
        radiation = cfg.radiation,
        microphysics = MicrophysicsConfig(eos = :free_energy, opacity = :stellar_z0, kinetics = :lte,
            include_deuterium = false, include_h2_ali = false, include_nucnet = true, include_neutrinos = true),
        convection = ConvectionConfig(enabled = true, alpha_mlt = 1.5, alpha_t = 0.01, fb_eps = 0.0))
    Y = primordial_composition(0.75, 0.25)
    Y[NucNet.IDX[:c12]] = 1e-9 / 12.0
    st0, p_out = _polytrope(nz, M, R, n_poly, cfg_z; Y_init = Y)
    st = SimState(nz, cfg; nnuc = NucNet.NS)
    # Y_nuc keeps the SimState primordial default: :primordial_coupled hard-errors for Z > 0 (plan item A1)
    for f in (:r, :m, :rho, :T, :E)
        getfield(st, f) .= getfield(st0, f)
    end
    st.x_chem[I_HP, :] .= 1.0 - 1e-8;  st.x_chem[I_H2, :] .= 1e-14
    st.x_chem[I_HEP, :] .= 1e-6;       st.x_chem[I_HEPP, :] .= 1.0 - 2e-6
    st.x_chem[I_DP, :] .= 1.0 - 1e-8;  st.x_chem[I_HD, :] .= 1e-14
    for j in 2:nz   # smooth, non-zero (no exact-zero upwind kink) velocity and positive TDC w
        st.u[j] = 50.0 * (st.r[j] / st.r[end]) * (1.0 + 0.1 * sin(0.7 * j))
        st.w[j] = w_core * (1.0 - (j - 1) / nz) + 1.0e2
    end
    bc = BoundarySpec(inner_kind = :wall, outer_kind = :free, p_outer = p_out,
                      rad_inner = :reflect, rad_outer = :cmb, T_rad_outer = st.T[end])
    return st, cfg, bc
end

"""
(iii) Partially ionized H/He front (Whalen+04-like set-up, 8e4 K central source, n_H ~ 1e4 cm^-3): analytic tanh
ionization profile, attenuated 6-group radiation field, full production physics.  Not a solved state; the
Jacobian check is state-independent.
"""
function _state_ionfront(; nz = 100)
    mesh = MeshConfig(geometry = :spherical, mode = :lagrangian, regular_centre = false)
    cfg = _prod_cfg(; mesh)
    ng = cfg.radiation.ngroups
    st = SimState(nz, cfg; nnuc = NucNet.NS)
    R_in, R_out, r_f = 1.0e13, 5.0e14, 1.5e14
    st.r .= [R_in * (R_out / R_in)^((j - 1) / nz) for j in 1:(nz + 1)]
    st.rho .= 2.2e-20
    st.m[1] = 0.0
    bsrc = zeros(ng); planck_group_fracs!(bsrc, 8.0e4, ng, cfg.radiation.edges_ev)
    bcmb = zeros(ng); planck_group_fracs!(bcmb, cfg.radiation.t_cmb, ng, cfg.radiation.edges_ev)
    nH = st.rho[1] * cfg.microphysics.x_primordial / M_H
    Efun(g, r, xH) = A_RAD * 8.0e4^4 * bsrc[g] * 0.25 * (R_in / r)^2 *
                     exp(-(g >= 4 ? 6.3e-18 * nH * (1.0 - xH) * (r - R_in) : 0.0)) +
                     A_RAD * cfg.radiation.t_cmb^4 * bcmb[g]
    xHp(r) = clamp(0.5 * (1.0 - tanh((r - r_f) / (0.15 * r_f))), 1e-6, 1.0 - 1e-6)
    for k in 1:nz
        rc = sqrt(st.r[k] * st.r[k + 1])
        x = xHp(rc)
        st.T[k] = 500.0 + 9500.0 * x * (1.0 + 0.013 * sin(1.7 * k))
        st.m[k + 1] = st.m[k] + st.rho[k] * (4π / 3) * (st.r[k + 1]^3 - st.r[k]^3)
        st.x_chem[I_HP, k]   = x
        st.x_chem[I_H2, k]   = 1e-5 * (1.0 - x) + 1e-9
        st.x_chem[I_HEP, k]  = 0.5 * x + 1e-8
        st.x_chem[I_HEPP, k] = 0.3 * x * x + 1e-12
        st.x_chem[I_DP, k]   = x
        st.x_chem[I_HD, k]   = 1e-6 * (1.0 - x) + 1e-12
        for g in 1:ng
            st.E[g, k] = max(Efun(g, rc, x), 1.0e-35)   # same positive floor as the ABN02 IC (exact 0 is not a state)
        end
    end
    for j in 1:(nz + 1), g in 1:ng   # outward free-streaming-like flux, strictly causal: 0 < F < c E on both sides
        st.F[g, j] = 0.5 * C_LIGHT * min(st.E[g, max(j - 1, 1)], st.E[g, min(j, nz)])
    end
    for j in 2:nz
        st.u[j] = 2.0e5 * (1.0 + 0.3 * sin(0.9 * j)) * xHp(st.r[j])+ 1.0e3
        st.w[j] = 1.0e2 * (1.0 + 0.5 * cos(0.5 * j))
    end
    @assert all(T -> abs(T - 6000.0) > 1.0 && abs(T - 8000.0) > 1.0, st.T)  # published-fit switch temperatures
    bc = BoundarySpec(inner_kind = :wall, outer_kind = :wall, rad_inner = :incident, T_rad_inner = 8.0e4,
                      rad_outer = :cmb, T_rad_outer = cfg.radiation.t_cmb)
    return st, cfg, bc
end

# ---- nkcheck helpers -------------------------------------------------------------------------------------
"""Equation label for row `eq` of `L` (for reports)."""
function _eqname(L::EqLayout, eq::Int)
    eq <= 5 && return ("r", "m", "u", "rho", "T")[eq]
    eq == L.iw && return "w(TDC FB)"
    if eq < L.ix0 + 1
        g = (eq - L.iE0 + 1) >> 1
        return isodd(eq - L.iE0) ? "E_$g" : "F_$g"
    end
    eq <= L.ix0 + L.ns && return "x_chem[$(eq - L.ix0)]"
    return "Y_nuc[$(eq - L.iy0)]"
end

"""Run nkcheck and print the per-equation rows that exceed 1e-6 (row, name, error)."""
function _nkgate(label, st, cfg, bc, dt, θ)
    L = EqLayout(cfg)
    t = @elapsed chk = nkcheck(st, build_old_stage(st, cfg), cfg, bc, dt, θ)
    bad = [(eq, _eqname(L, eq), chk.per_eq_max[eq]) for eq in 1:L.neqn if chk.per_eq_max[eq] >= 1e-6]
    @info "nkcheck[$label] neqn=$(L.neqn) max_rel_err=$(chk.max_rel_err) (eq $(chk.worst_eq) = $(_eqname(L, chk.worst_eq)), node $(chk.worst_block)) two_dec_err=$(chk.two_dec_err) plateau_ok=$(chk.plateau_ok) ad_repeat_err=$(chk.ad_repeat_err) rows>=1e-6=$bad  ($(round(t; digits = 1)) s)"
    return chk, bad
end

# ============================================================================================================
# TESTS
# ============================================================================================================

@testset "Production gates (V2_PRODUCTION_PLAN D1-D4)" begin


    # ========================================================================================================
    # D1. nkcheck on the FULL production configuration, 100 zones, three physically distinct states.
    #     Criterion = the one used by the existing nkcheck tests (test_section4_5_gates, test_phase3):
    #     ad_repeat_err == 0 (bit-identical AD), max_rel_err < 1e-6, and the two-decade plateau rule
    #     (plateau_ok: two_dec_err <= 1e-5).  Not loosened.
    # ========================================================================================================
    _gate_on("D1") && @testset "D1 nkcheck, production config (6 groups, TDC, coupled kinetics + D, H2 ALI, NucNet, neutrinos)" begin
        # ---- (i) ABN02 IC advanced 2 accepted steps ----------------------------------------------------
        @testset "(i) ABN02 IC + 2 steps" begin
            st, cfg, bc = _state_abn02(nz = 100, nsteps = 2)
            L = EqLayout(cfg)
            @test L.neqn == 43 && st.nz == 100
            chk, bad = _nkgate("i ABN02", st, cfg, bc, st.dt_next, 1.0)
            @test chk.ad_repeat_err == 0.0
            # FINDING 1 (TDC row): the IC core is uniform and w = 0 exactly, so F_tdc(w = 0) = 0 to round-off:
            # the state sits ON the exact-FB corner (w, F) = (0, 0), where phi(w, F) = w + F - sqrt(w^2 + F^2)
            # is homogeneous of degree 1 (not differentiable).  AD returns the (1, 1) slope, central FD the
            # direction-averaged one; the mismatch is the same at every eps (7 decades): 0.53 at row w, node 17.
            # This is the corner the continuation in newton_solve! exists for; it is NOT an AD bug.
            @test_broken chk.per_eq_max[L.iw] < 1e-6
            # FINDING 2 (group-flux rows F_2, F_4): AD/FD disagree at 6e-5 (row 9, node 30) and 1.9e-6 (row 13)
            # with no plateau; AD repeats bit-identically.  Present with convection/NucNet/neutrinos/H2-ALI/slab
            # switches each off, for H2, H+ and T varied; ABSENT with opacity = :constant or kinetics = :none.
            # Column probe at row 9, node 30: the dominant column (E_2, 7.5e8) agrees with AD to 5e-6 at
            # eps = 1e-3 and FD degrades monotonically as eps shrinks (cancellation in the flux row); trace-species
            # columns (x_HeII, x_HD) are FD-noise limited.  Responsible term: multigroup_primordial opacity
            # (T_spec / Rosseland-weight path) on gas-dominated states (T_gas = 253 K vs CMB-tail E_g >= 2).
            @test_broken chk.per_eq_max[9] < 1e-6
            @test_broken chk.per_eq_max[13] < 1e-6
            @test_broken chk.max_rel_err < 1e-6
            @test_broken chk.plateau_ok
            @test chk.per_eq_max[9] < 1e-3 && chk.per_eq_max[13] < 1e-4   # regression guard on the broken rows (measured 6.4e-5, 1.9e-6); NOT the gate
            # Every other row passes the unmodified criterion.
            other = [eq for eq in 1:L.neqn if eq != L.iw && eq != 9 && eq != 13]
            @test all(chk.per_eq_max[eq] < 1e-6 for eq in other)

            # Same state with the TDC unknown moved off the corner (w = 1e3 cm/s, F_tdc != 0): the w row passes.
            st2 = copy(st); st2.w[2:st.nz] .= 1.0e3
            chk2, _ = _nkgate("i ABN02, w=1e3", st2, cfg, bc, st.dt_next, 1.0)
            @test chk2.ad_repeat_err == 0.0
            @test chk2.per_eq_max[L.iw] < 1e-6
            @test all(chk2.per_eq_max[eq] < 1e-6 for eq in other)
        end

        # ---- (ii) hydrostatic convective protostar, TDC w > 0 -------------------------------------------
        @testset "(ii) hydrostatic convective protostar (w > 0)" begin
            st, cfg, bc = _state_star(nz = 100)
            L = EqLayout(cfg)
            @test minimum(st.w[2:st.nz]) > 0.0
            chk, bad = _nkgate("ii star", st, cfg, bc, 1.0e2, 1.0)
            @test chk.ad_repeat_err == 0.0
            @test chk.plateau_ok
            # FINDING 3: TDC row at the outermost convective interface (node = nz, adjacent to the free outer
            # boundary): AD = -33.674502, FD = -33.674430 (eps 1e-3), -33.674452 (1e-4): a reproducible 1.5e-6
            # relative difference (FD noise only grows below 1e-4), i.e. just above the 1e-6 gate.  All other rows pass.
            @test_broken chk.max_rel_err < 1e-6
            @test all(chk.per_eq_max[eq] < 1e-6 for eq in 1:L.neqn if eq != L.iw)
            @test chk.per_eq_max[L.iw] < 1e-5
        end

        # ---- (iii) ionization front, partially ionized H/He zones ---------------------------------------
        @testset "(iii) ionization front (partially ionized H, He)" begin
            st, cfg, bc = _state_ionfront(nz = 100)
            @test count(x -> 0.05 < x < 0.95, st.x_chem[I_HP, :]) >= 5
            chk, bad = _nkgate("iii ionfront", st, cfg, bc, 1.0e3, 1.0)
            @test chk.ad_repeat_err == 0.0
            # FINDING 4: with TDC on, the AD J.v has NON-FINITE entries (51: rows x_chem[1:6], Y_nuc[1:19], w at
            # nodes 99, 100; the residual VALUES are finite).  Bisect: gone with convection off; unchanged with
            # NucNet off (13 rows, x_chem + w), D off, trace abundances/T/w changed.  Responsible term: the TDC
            # interface block (Residuals._eval_tdc_block!, zone-99 thermo from _zone_conv_thermo_lresp) on the cold
            # neutral outer slab (T = 500 K, n_H = 1e4, x_H+ = 1e-6, g tiny): an AD-only 0*Inf / sqrt(0).
            @test_broken isfinite(chk.max_rel_err) && chk.max_rel_err < 1e-6
            @test_broken chk.plateau_ok
            # Everything except the TDC block (6 groups, partially ionized H/He/D chemistry, NucNet, neutrinos,
            # I-front radiation) passes the unmodified criterion with convection disabled.
            cfg_nc = _with(cfg; convection = _with(cfg.convection; enabled = false))
            chk_nc, _ = _nkgate("iii ionfront, convection off", st, cfg_nc, bc, 1.0e3, 1.0)
            @test chk_nc.ad_repeat_err == 0.0
            # FINDING 5: x_chem[1] (x_H+) row, node 2 (inside the HII region, x_H+ = 1 - 4e-6, T = 9968 K, 6-group
            # field): 4.5e-6, two-decade 1.2e-4, no plateau.  Column probe: the mismatching columns are the trace
            # species x_H2 (1e-9), x_HeIII, x_D+/HD at nodes 2-4: AD 1.0e13 vs FD -1e14 ... -5e15 growing as eps
            # shrinks, or exactly 0 (below the rounding floor of a ~1e19-sized photo-ionization/recombination
            # row).  FD-limited cancellation, not demonstrated AD defect; the gate as defined cannot certify it.
            @test_broken chk_nc.max_rel_err < 1e-6
            @test_broken chk_nc.plateau_ok
            @test chk_nc.max_rel_err < 1e-4   # regression guard (measured 4.5e-6); NOT the gate
            @test all(chk_nc.per_eq_max[eq] < 1e-6 for eq in 1:EqLayout(cfg_nc).neqn if eq != 18 && eq != 22)
        end
    end

    # ========================================================================================================
    # D2. Restart bit-identity: N continuous steps vs (N/2 steps -> HDF5 checkpoint -> fresh state + fresh
    #     NKWorkspace -> N/2 steps).  Full production physics (nh2lev = 0, see below).  The continuous run is
    #     checkpointed at step N/2 (writing a checkpoint does not touch the state), so the two runs share the
    #     first N/2 steps.  Every array is compared bitwise (UInt64 reinterpretation), plus dt history.
    # ========================================================================================================
    _gate_on("D2") && @testset "D2 restart bit-identity over N steps (production physics)" begin
        nz = parse(Int, get(ENV, "TITAN_GATES_D2_NZ", "6"))
        N  = parse(Int, get(ENV, "TITAN_GATES_D2_STEPS", "50"))
        @test N >= 50 && iseven(N)
        st0, cfg, bc = _state_abn02(nz = nz, nsteps = 0)
        # Production builds carry nh2lev = 0: with populations allocated, the post-step H2 ALI hard-errors
        # (level-resolved collisional tables are not bundled, H2Levels.jl:209).  FINDING, see report.
        stA = st0
        @test stA.nh2lev == 0
        L = EqLayout(cfg)
        nkA = NKWorkspace(L.neqn, nz + 1; max_gmres = cfg.solver.gmres_max_iter)
        x_0 = copy(stA.x_chem); Y_0 = copy(stA.Y_nuc); w_0 = copy(stA.w)
        dts = Float64[]; modes = Symbol[]
        bits(a) = reinterpret(UInt64, vec(a))
        mkpath(GATES_SCRATCH)
        mktempdir(GATES_SCRATCH) do dir
            ck = joinpath(dir, "ck_half.h5")
            for i in 1:N
                r = advance_step!(stA, nkA, cfg, bc, L)
                @test r.ok
                r.ok || break
                push!(dts, r.dt_used); push!(modes, r.mode)
                i == N ÷ 2 && save_checkpoint(ck, stA, cfg)
            end
            stB, cfgB = load_checkpoint(ck)
            @test cfgB == cfg
            @test stB.step == N ÷ 2
            nkB = NKWorkspace(L.neqn, nz + 1; max_gmres = cfgB.solver.gmres_max_iter)
            dtsB = Float64[]
            for i in (N ÷ 2 + 1):N
                r = advance_step!(stB, nkB, cfgB, bc, L)
                @test r.ok
                r.ok || break
                push!(dtsB, r.dt_used)
            end
            @test dtsB == dts[(N ÷ 2 + 1):N]                         # dt history bit-identical
            @test stB.step == stA.step == N
            @test reinterpret(UInt64, stA.time) == reinterpret(UInt64, stB.time)
            @test reinterpret(UInt64, stA.dt) == reinterpret(UInt64, stB.dt)
            @test reinterpret(UInt64, stA.dt_next) == reinterpret(UInt64, stB.dt_next)
            for f in (:r, :m, :u, :F, :w, :rho, :T, :E, :x_chem, :Y_nuc)
                @test bits(getfield(stA, f)) == bits(getfield(stB, f))
            end
            for f in fieldnames(typeof(stA.ctrl))
                @test getfield(stA.ctrl, f) === getfield(stB.ctrl, f)
            end
            @test isequal(stA, stB)
        end
        # the run really evolved the quantities the checkpoint must carry
        @test maximum(abs.(stA.x_chem .- x_0)) > 1e-8
        @test maximum(abs.(stA.w .- w_0)) > 0.0
        @info "D2: nz=$nz N=$N modes=$(Dict(m => count(==(m), modes) for m in unique(modes))) t_end=$(stA.time) s"
    end

    # ========================================================================================================
    # D3. Fischer-Burmeister smoothing continuation is only a globalization: its final (eps = 0) stage solves
    #     the unchanged exact discrete system.  State: ABN02 IC + 3 steps (nz = 24, production physics) -- TDC w > 0
    #     in some zones and w = 0 / F ~ 0 corner zones elsewhere, i.e. the complementarity row is genuinely active.
    # ========================================================================================================
    _gate_on("D3") && @testset "D3 FB continuation == exact solve; final stage satisfies the exact residual" begin
        st_n, cfg, bc = _state_abn02(nz = 24, nsteps = 3)
        @test count(>(1e-30), st_n.w) >= 1   # at least one zone with the TDC unknown active
        L = EqLayout(cfg)
        nk = NKWorkspace(L.neqn, st_n.nz + 1; max_gmres = cfg.solver.gmres_max_iter)
        dt = st_n.dt_next
        old = build_old_stage(st_n, cfg)
        guess() = (g = copy(st_n); @. g.r = st_n.r + st_n.u * dt; g)
        kw = (u_grid_prescribed = nothing, trace_x_weight = 1e-8, underflow_guard = 1e-250)
        tol = cfg.solver.newton_tol

        # (a) _cfg_with_fbeps changes fb_eps and nothing else
        c1 = NewtonKrylov._cfg_with_fbeps(cfg, 1.0e-6)
        @test c1.convection.fb_eps == 1.0e-6
        @test _with(c1; convection = cfg.convection) == cfg
        @test NewtonKrylov._cfg_with_fbeps(cfg, cfg.convection.fb_eps) == cfg
        @test cfg.convection.fb_eps == 0.0 && cfg.convection.enabled

        # direct exact solve (the path newton_solve! takes first)
        st_d = guess()
        rd = newton_solve!(st_d, old, nk, cfg, bc, L, dt, 1.0)
        @test rd.converged
        # continuation sequence, called directly (no production switch): 1e-6 -> 1e-10 -> exact
        st_c = guess()
        rc = NewtonKrylov._fb_continuation!(st_c, old, nk, cfg, bc, L, dt, 1.0; kw...)
        @test rc.converged
        @test rc.trueres <= max(10.0 * tol, 1.0e-8)

        # relative distance between the two solutions, per variable (scaled by max(|x|, floor))
        rel(a, b; fl = 0.0) = maximum(abs.(a .- b) ./ max.(abs.(b), fl, 1e-300))
        d_T   = rel(st_c.T,   st_d.T)
        d_rho = rel(st_c.rho, st_d.rho)
        # radiation energies: weighted like the solver's own step norm (groups below 1e-10 of the zone total are
        # not resolved by the Newton tolerance)
        Etot = vec(sum(st_d.E; dims = 1))'
        d_E   = maximum(abs.(st_c.E .- st_d.E) ./ max.(st_d.E, 1e-10 .* Etot))
        d_x   = rel(st_c.x_chem, st_d.x_chem; fl = 1e-8)
        d_w   = maximum(abs.(st_c.w .- st_d.w))
        d_u   = maximum(abs.(st_c.u .- st_d.u)) / max(maximum(abs.(st_d.u)), 1.0)
        @info "D3: direct=$rd continuation=$rc  max rel diff T=$d_T rho=$d_rho E=$d_E x=$d_x |dw|=$d_w u=$d_u"
        @test d_T < 10 * tol && d_rho < 10 * tol && d_E < 10 * tol && d_x < 10 * tol && d_u < 10 * tol
        @test d_w < 10 * tol * max(maximum(abs.(st_d.w)), 1.0)

        # the final iterate satisfies the EXACT residual: one more exact core solve converges immediately,
        # at the (unchanged) iterate to Newton tolerance
        st_chk = copy(st_c)
        rx = NewtonKrylov._newton_solve_core!(st_chk, old, nk, cfg, bc, L, dt, 1.0; kw...)
        @test rx.converged && rx.niters == 1
        @test rx.trueres <= max(10.0 * tol, 1.0e-8)
        @test rel(st_chk.T, st_c.T) < 10 * tol && rel(st_chk.rho, st_c.rho) < 10 * tol

        # the smoothed stage genuinely solves a DIFFERENT system (continuation is not a no-op) ...
        st_s = guess()
        rs = NewtonKrylov._newton_solve_core!(st_s, old, nk, c1, bc, L, dt, 1.0; kw...)
        @test rs.converged
        d_s = max(rel(st_s.T, st_d.T), rel(st_s.rho, st_d.rho), maximum(abs.(st_s.w .- st_d.w)) / max(maximum(abs.(st_d.w)), 1.0))
        @info "D3: eps=1e-6 stage differs from the exact solution by $d_s"
        # ... and the exact stage removes that difference (final distance to direct << smoothed distance, or both at tol)
        @test d_s > 10 * tol
    end

    # ========================================================================================================
    # D4. TR-BDF2 temporal order = 2.  Smooth problem: spatially uniform non-equilibrium gas/radiation thermal
    #     relaxation (ideal gas, grey radiation, constant opacity) through the full stage driver advance_step!
    #     with FIXED dt (dt_min = dt_init = dt_max, so every step is the TR-BDF2 pair of Newton solves).
    #     Error vs a dt/16 reference at fixed t_end; observed order from successive halvings.
    # ========================================================================================================
    _gate_on("D4") && @testset "D4 TR-BDF2 observed order = 2.0 +- 0.2 (radiative relaxation, dt, dt/2, dt/4 vs dt/16)" begin
        t_end = 0.4
        function relax(nsteps)
            dt = t_end / nsteps
            cfg = TitanConfig(
                mesh = MeshConfig(geometry = :planar, mode = :eulerian, regular_centre = false),
                hydro = HydroConfig(gravity = :none),
                radiation = RadiationConfig(enabled = true, ngroups = 1, edges_ev = Float64[]),
                microphysics = MicrophysicsConfig(eos = :ideal, gamma_ideal = 5.0 / 3.0, mu_ideal = 1.0,
                    opacity = :constant, kappa_const = 0.4, kinetics = :none, include_deuterium = false,
                    include_h2_ali = false, include_nucnet = false, include_neutrinos = false),
                convection = ConvectionConfig(enabled = false),
                solver = SolverConfig(integrator = :trbdf2, dt_init = dt, dt_min = dt, dt_max = dt,
                                      newton_tol = 1e-12, newton_max_iter = 40, max_retries = 1))
            nz = 3
            st = SimState(nz, cfg)
            st.r .= collect(range(0.0, 1.0e8; length = nz + 1))
            st.rho .= 1.0e-8; st.T .= 2.0e4
            st.m .= [0.0; cumsum(st.rho .* diff(st.r))]
            st.E .= A_RAD * 1.0e4^4
            st.dt_next = dt
            bc = BoundarySpec(inner_kind = :wall, outer_kind = :wall, rad_inner = :reflect, rad_outer = :reflect)
            L = EqLayout(cfg)
            nk = NKWorkspace(L.neqn, nz + 1; max_gmres = 40)
            for _ in 1:nsteps
                r = advance_step!(st, nk, cfg, bc, L)
                (r.ok && r.mode == :trbdf2 && r.dt_used == dt) || return nothing
            end
            return (T = st.T[2], E = st.E[1, 2], t = st.time)
        end
        N0 = 16
        ref = relax(16 * N0)
        runs = [relax(N0), relax(2 * N0), relax(4 * N0)]
        @test ref !== nothing && all(!isnothing, runs)
        err(y) = max(abs(y.T - ref.T) / ref.T, abs(y.E - ref.E) / ref.E)
        e = [err(y) for y in runs]
        p = [log2(e[1] / e[2]), log2(e[2] / e[3])]
        @info "D4: errors vs dt/16 reference (dt = t_end/$N0, /2, /4) e=$e observed_order=$p T_ref=$(ref.T) E_ref=$(ref.E)"
        @test all(isapprox(y.t, t_end; rtol = 1e-12) for y in runs)
        @test e[3] > 1e-9                       # well above Newton-tolerance noise
        @test all(1.8 <= q <= 2.2 for q in p)
    end
end
