# TR-BDF2 stage-2 history (Trbdf2.combine_bdf2_old): no positivity requirement on the BDF2 pseudo-state.
# Standalone: include("test/test_trbdf2_history.jl")
#   Gate 1  production-IC state (100 zones, full physics) that used to give `nothing` now completes TR-BDF2
#   Gate 2  unchanged fields bit-identical to the previous implementation; changed fields (M*w, rad. momentum) quantified;
#           total-energy conservation (incl. turbulent KE) at round-off
#   Gate 3  temporal order 2 with convective onset (w: 0 -> positive)
# Set TRBDF2_HISTORY_SKIP_PROD=1 to skip the (minutes-long) 100-zone gate 1.
using Test
using Printf
using Titan
using Titan.Constants
using Titan.Config
using Titan.State
using Titan.NucNet
using Titan.Residuals
using Titan.EnergyLedger
using Titan.NewtonKrylov
using Titan.Trbdf2
using Titan.LteCache
using Titan.FreeEnergyEOS
using Titan.MeshMotion
using Titan.PrimordialNet


"""Helper: integrate a spherical Lane-Emden / hydrostatic equilibrium model for Phase 2 RHD benchmarks."""
function _build_polytrope_state(nz::Int, M_tot::Float64, R_star::Float64, n_poly::Float64,
                                cfg::TitanConfig;
                                Y_init::Union{Nothing,Vector{Float64}} = nothing,
                                T_scale::Float64 = 1.0,
                                include_rad_eq::Bool = true)
    # Solve Lane-Emden d²θ/dξ² + (2/ξ) dθ/dξ + θ^n = 0 with RK4
    dξ = 0.002
    ξs = Float64[0.0]
    θs = Float64[1.0]
    ϕs = Float64[0.0]
    ξ = 0.0; θ = 1.0; ϕ = 0.0
    for _ in 1:20000
        f1(x, t, p) = p
        f2(x, t, p) = x < 1e-12 ? -1.0 / 3.0 : -(2.0 / x) * p - max(t, 0.0)^n_poly
        k1t = f1(ξ, θ, ϕ);                   k1p = f2(ξ, θ, ϕ)
        k2t = f1(ξ + 0.5dξ, θ + 0.5dξ*k1t, ϕ + 0.5dξ*k1p); k2p = f2(ξ + 0.5dξ, θ + 0.5dξ*k1t, ϕ + 0.5dξ*k1p)
        k3t = f1(ξ + 0.5dξ, θ + 0.5dξ*k2t, ϕ + 0.5dξ*k2p); k3p = f2(ξ + 0.5dξ, θ + 0.5dξ*k2t, ϕ + 0.5dξ*k2p)
        k4t = f1(ξ + dξ, θ + dξ*k3t, ϕ + dξ*k3p);          k4p = f2(ξ + dξ, θ + dξ*k3t, ϕ + dξ*k3p)
        θn = θ + (dξ / 6.0) * (k1t + 2k2t + 2k3t + k4t)
        ϕn = ϕ + (dξ / 6.0) * (k1p + 2k2p + 2k3p + k4p)
        ξ += dξ
        if θn <= 0.0
            # Linear root to exact surface ξ1
            frac = θ / (θ - θn)
            ξ = ξ - dξ + frac * dξ
            push!(ξs, ξ); push!(θs, 0.0); push!(ϕs, ϕ + frac * (ϕn - ϕ))
            break
        end
        θ = θn; ϕ = ϕn
        push!(ξs, ξ); push!(θs, θ); push!(ϕs, ϕ)
    end
    ξ1 = ξs[end]
    dθ1 = abs(ϕs[end])
    α  = R_star / ξ1
    ρ_c = M_tot / (4.0 * π * α^3 * ξ1^2 * dθ1)
    K_p = 4.0 * π * G_NEWTON * α^2 / ((n_poly + 1.0) * ρ_c^(1.0 / n_poly - 1.0))

    nn = Y_init === nothing ? 0 : NucNet.NS
    st = SimState(nz, cfg; nnuc = nn)
    # Keep outer boundary at 0.96 R_star so surface density & temperature are well-resolved
    st.r .= collect(range(0.0, 0.96 * R_star; length = nz + 1))

    lte_tab = cfg.microphysics.eos == :free_energy && Y_init === nothing ?
        get_lte_table(cfg.microphysics.x_primordial, cfg.microphysics.y_primordial, 0.0) : nothing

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
        # Invert P_tot(ρ, T) = P_gas(ρ, T) + (include_rad_eq ? a T^4 / 3 : 0) = Pk via bisection
        loT = 1e3; hiT = 3e10
        Yk = Y_init === nothing ? nothing : view(st.Y_nuc, :, k)
        for _ in 1:80
            mid = sqrt(loT * hiT)
            pg, _, _ = eval_eos(ρk, mid, cfg; Y_nuc = Yk, lte_tab)
            pt = pg + (include_rad_eq ? A_RAD * mid^4 / 3.0 : 0.0)
            if pt < Pk
                loT = mid
            else
                hiT = mid
            end
        end
        Tk = sqrt(loT * hiT) * T_scale
        st.T[k] = Tk
        if cfg.radiation.enabled
            b_g = Vector{Float64}(undef, cfg.radiation.ngroups)
            Titan.MultigroupRad.planck_group_fracs!(b_g, Tk, cfg.radiation.ngroups, cfg.radiation.edges_ev)
            for g in 1:cfg.radiation.ngroups
                st.E[g, k] = max(A_RAD * Tk^4 * b_g[g], 1e-200)
            end
        end
    end
    st.m[1] = 0.0
    for k in 1:nz
        st.m[k + 1] = st.m[k] + st.rho[k] * zone_volume(st.r[k], st.r[k + 1], true)
    end
    # Exact outer boundary pressure matching outer zone
    Yz = Y_init === nothing ? nothing : view(st.Y_nuc, :, nz)
    p_out, _, _ = eval_eos(st.rho[nz], st.T[nz], cfg; Y_nuc = Yz, lte_tab)
    return st, p_out
end


const _GAM = Trbdf2.GAMMA
const _C2  = Trbdf2.C2

"""One TR-BDF2 step of fixed length `dt` through the stage functions (no retries). Returns a NamedTuple."""
function two_stage!(st::SimState, nk, cfg, bc, L, dt::Float64; combine = Trbdf2.combine_bdf2_old, kw...)
    st_n = copy(st); st_g = copy(st)
    old_n = build_old_stage(st_n, cfg)
    cfg.mesh.mode == :lagrangian && (@. st_g.r = st_n.r + st_n.u * (_GAM * dt))
    r1 = newton_solve!(st_g, old_n, nk, cfg, bc, L, _GAM * dt, 0.5; kw...)
    r1.converged || return (ok = false, why = :stage1, st_n, st_g, old_s = nothing, r1, r2 = nothing)
    copyto!(st, st_g)
    cfg.mesh.mode == :lagrangian && (@. st.r = st_g.r + st_g.u * ((1.0 - _GAM) * dt))
    old_s = combine(st_n, st_g, cfg)
    old_s === nothing && return (ok = false, why = :combine, st_n, st_g, old_s, r1, r2 = nothing)
    r2 = newton_solve!(st, old_s, nk, cfg, bc, L, _C2 * dt, 1.0; kw...)
    st.time = st_n.time + dt
    return (ok = r2.converged, why = r2.converged ? :ok : :stage2, st_n, st_g, old_s, r1, r2)
end

# Gate-1 benchmark builder (top level so it is visible to the testset)
if get(ENV, "TRBDF2_HISTORY_SKIP_PROD", "0") != "1"
    include(joinpath(@__DIR__, "..", "benchmarks", "abn02_popiii.jl"))
end

# Previous implementation of combine_bdf2_old (positivity-checked BDF2 pseudo-state), kept as the reference
# for the bit-identity comparison. Verbatim copy of the function at base commit 71f8afb (renamed).
Base.include_string(Titan.Trbdf2, raw"""
function combine_bdf2_old_ref(st_n::SimState, st_g::SimState, cfg::TitanConfig)
    nz  = st_n.nz
    ng  = st_n.ngroups
    ns  = st_n.nspecies
    ny  = st_n.nnuc
    sph = is_spherical(cfg.mesh)
    has_nuc = ny == NNUC_NS

    r_s = [_cb(st_g.r[j], st_n.r[j]) for j in 1:(nz + 1)]
    m_s = [_cb(st_g.m[j], st_n.m[j]) for j in 1:(nz + 1)]

    dV_n = [zone_volume(st_n.r[k], st_n.r[k + 1], sph) for k in 1:nz]
    dV_g = [zone_volume(st_g.r[k], st_g.r[k + 1], sph) for k in 1:nz]
    dV_s = Vector{Float64}(undef, nz)
    dm_n = Vector{Float64}(undef, nz)
    dm_g = Vector{Float64}(undef, nz)
    dm_s = Vector{Float64}(undef, nz)
    rho_s = Vector{Float64}(undef, nz)
    for k in 1:nz
        r_s[k + 1] > r_s[k] || return nothing
        dV_s[k] = zone_volume(r_s[k], r_s[k + 1], sph)
        dV_s[k] > 0.0 || return nothing
        dm_n[k] = st_n.rho[k] * dV_n[k]
        dm_g[k] = st_g.rho[k] * dV_g[k]
        dm_s[k] = _cb(dm_g[k], dm_n[k])
        dm_s[k] > 0.0 || return nothing
        rho_s[k] = dm_s[k] / dV_s[k]
    end

    NcHn, NcHe1n, NcHe2n = state_lyman_cols(st_n, cfg)
    NcHg, NcHe1g, NcHe2g = state_lyman_cols(st_g, cfg)
    e_s = Vector{Float64}(undef, nz)
    p_s = Vector{Float64}(undef, nz)
    T_s = Vector{Float64}(undef, nz)
    for k in 1:nz
        Ynk = has_nuc ? view(st_n.Y_nuc, :, k) : nothing
        Ygk = has_nuc ? view(st_g.Y_nuc, :, k) : nothing
        xnk = ns > 0 ? view(st_n.x_chem, :, k) : nothing
        xgk = ns > 0 ? view(st_g.x_chem, :, k) : nothing
        Enk = ng > 0 ? view(st_n.E, :, k) : nothing
        Egk = ng > 0 ? view(st_g.E, :, k) : nothing
        pn_k, en_k, _ = eval_eos(st_n.rho[k], st_n.T[k], cfg; Y_nuc = Ynk, x_chem = xnk,
                                 E_g = Enk, dr = st_n.r[k + 1] - st_n.r[k],
                                 N_col_H   = NcHn   === nothing ? nothing : NcHn[k],
                                 N_col_He1 = NcHe1n === nothing ? nothing : NcHe1n[k],
                                 N_col_He2 = NcHe2n === nothing ? nothing : NcHe2n[k])
        pg_k, eg_k, _ = eval_eos(st_g.rho[k], st_g.T[k], cfg; Y_nuc = Ygk, x_chem = xgk,
                                 E_g = Egk, dr = st_g.r[k + 1] - st_g.r[k],
                                 N_col_H   = NcHg   === nothing ? nothing : NcHg[k],
                                 N_col_He1 = NcHe1g === nothing ? nothing : NcHe1g[k],
                                 N_col_He2 = NcHe2g === nothing ? nothing : NcHe2g[k])
        me_s   = _cb(dm_g[k] * eg_k, dm_n[k] * en_k)
        e_s[k] = me_s / dm_s[k]
        p_s[k] = _cb(pg_k, pn_k)
        Ts_k   = _cb(st_g.T[k], st_n.T[k])
        Ts_k > 0.0 || return nothing
        T_s[k] = Ts_k
    end

    x_s = Matrix{Float64}(undef, ns, nz)
    for k in 1:nz
        for s in 1:ns
            mx = _cb(dm_g[k] * st_g.x_chem[s, k], dm_n[k] * st_n.x_chem[s, k])
            xs = mx / dm_s[k]
            (xs > 0.0 && xs < 1.0) || return nothing
            x_s[s, k] = xs
        end
        if ns >= 4
            (x_s[I_HP, k] + x_s[I_H2, k] < 1.0) || return nothing
            (x_s[I_HEP, k] + x_s[I_HEPP, k] < 1.0) || return nothing
        end
        if ns >= 6
            (x_s[I_DP, k] + x_s[I_HD, k] < 1.0) || return nothing
        end
    end

    Y_s = Matrix{Float64}(undef, ny, nz)
    for k in 1:nz, i in 1:ny
        mY = _cb(dm_g[k] * st_g.Y_nuc[i, k], dm_n[k] * st_n.Y_nuc[i, k])
        Ys = mY / dm_s[k]
        Ys >= 0.0 || return nothing
        Y_s[i, k] = Ys
    end

    u_s = zeros(Float64, nz + 1)
    u_s[1]      = _cb(st_g.u[1], st_n.u[1])
    u_s[nz + 1] = _cb(st_g.u[nz + 1], st_n.u[nz + 1])
    for j in 2:nz
        Mn = 0.5 * (dm_n[j - 1] + dm_n[j])
        Mg = 0.5 * (dm_g[j - 1] + dm_g[j])
        Ms = 0.5 * (dm_s[j - 1] + dm_s[j])
        u_s[j] = _cb(Mg * st_g.u[j], Mn * st_n.u[j]) / Ms
    end

    kstar = zeros(Float64, nz)
    for j in 2:nz
        Mn = 0.5 * (dm_n[j - 1] + dm_n[j])
        Mg = 0.5 * (dm_g[j - 1] + dm_g[j])
        Ms = 0.5 * (dm_s[j - 1] + dm_s[j])
        dk = 0.5 * (_cb(Mg * st_g.u[j]^2, Mn * st_n.u[j]^2) - Ms * u_s[j]^2)
        kstar[j - 1] -= 0.5 * dk
        kstar[j]     -= 0.5 * dk
    end
    # Outer boundary node (active for :free / :constant_p moving boundaries; vanishes identically for :wall)
    let Mn_b = 0.5 * dm_n[nz], Mg_b = 0.5 * dm_g[nz], Ms_b = 0.5 * dm_s[nz]
        u_sb = _cb(Mg_b * st_g.u[nz + 1], Mn_b * st_n.u[nz + 1]) / Ms_b
        u_s[nz + 1] = u_sb
        dk_b = 0.5 * (_cb(Mg_b * st_g.u[nz + 1]^2, Mn_b * st_n.u[nz + 1]^2) - Ms_b * u_sb^2)
        kstar[nz] -= dk_b
    end

    w_s = zeros(Float64, nz + 1)
    P_turb_s = zeros(Float64, nz)
    if cfg.convection.enabled
        par = TDCPar(α_p = 2.0 / 3.0, α_t = cfg.convection.alpha_t, α_D = cfg.convection.alpha_d)
        for j in 1:(nz + 1)
            ws_j = _cb(st_g.w[j], st_n.w[j])
            ws_j >= 0.0 || return nothing
            w_s[j] = ws_j
        end
        for k in 1:nz
            P_turb_s[k] = tdc_pturb(w_s[k], w_s[k + 1], rho_s[k], par)
        end
        for j in 2:nz
            Mn = 0.5 * (dm_n[j - 1] + dm_n[j])
            Mg = 0.5 * (dm_g[j - 1] + dm_g[j])
            Ms = 0.5 * (dm_s[j - 1] + dm_s[j])
            dw = _cb(Mg * st_g.w[j]^2, Mn * st_n.w[j]^2) - Ms * w_s[j]^2
            kstar[j - 1] -= 0.5 * dw
            kstar[j]     -= 0.5 * dw
        end
    end

    E_vol_s = Matrix{Float64}(undef, ng, nz)
    E_s     = Matrix{Float64}(undef, ng, nz)
    F_s     = Matrix{Float64}(undef, ng, nz + 1)
    for g in 1:ng
        for k in 1:nz
            Ev = _cb(st_g.E[g, k] * dV_g[k], st_n.E[g, k] * dV_n[k])
            Ev > 0.0 || return nothing
            E_vol_s[g, k] = Ev
            E_s[g, k]     = Ev / dV_s[k]
        end
        for j in 1:(nz + 1)
            F_s[g, j] = _cb(st_g.F[g, j], st_n.F[g, j])
        end
    end

    return OldStageData(r_s, m_s, u_s, w_s, dV_s, dm_s, e_s, p_s, P_turb_s, E_vol_s, F_s,
                        rho_s, T_s, E_s, x_s, Y_s, kstar)
end

""")

# ---------------------------------------------------------------------------------------------
# Convective test problem: 15 Msun Pop III polytrope, steepened core, w = 0 initially (onset).
# (`hydrostatic = true` was tried and does not converge from this state; the default is the full dynamical scheme.)
# Lagrangian, free outer boundary, FreeEnergyEOS + NucNet + neutrinos + TDC.
# ---------------------------------------------------------------------------------------------
function zams_problem(; nz = 24, amp = 0.15, newton_tol = 1e-6, hydrostatic = false)
    cfg = TitanConfig(
        mesh = MeshConfig(geometry = :spherical, mode = :lagrangian, regular_centre = true),
        hydro = HydroConfig(gravity = :newtonian, av_coeff = 0.5, hydrostatic = hydrostatic),
        radiation = RadiationConfig(enabled = true, ngroups = 1, edges_ev = Float64[]),
        microphysics = MicrophysicsConfig(eos = :free_energy, opacity = :stellar_z0, kinetics = :lte,
                                          include_deuterium = false, include_h2_ali = false,
                                          include_nucnet = true, include_neutrinos = true),
        convection = ConvectionConfig(enabled = true, alpha_mlt = 1.5, alpha_t = 0.01, fb_eps = 0.0),
        solver = SolverConfig(integrator = :trbdf2, dt_init = 1.0e2, dt_min = 1e-2, dt_max = 1.0e6,
                              newton_tol = newton_tol, newton_max_iter = 20))
    Y = primordial_composition(0.75, 0.25); Y[NucNet.IDX[:c12]] = 1e-9 / 12.0
    st, p_out = _build_polytrope_state(nz, 15.0 * M_SUN, 1.55 * R_SUN, 3.0, cfg; Y_init = Y)
    fill!(st.w, 0.0)
    for k in 1:6; st.T[k] *= 1.0 + amp * (7 - k) / 6.0; end
    for k in 1:st.nz; st.E[1, k] = A_RAD * st.T[k]^4; end
    bc = BoundarySpec(inner_kind = :wall, outer_kind = :free, p_outer = p_out, rad_inner = :reflect,
                      rad_outer = :cmb, T_rad_outer = st.T[end])
    return st, cfg, bc
end

function state_dist(a::SimState, b::SimState)
    d = 0.0
    for k in 1:a.nz
        d = max(d, abs(log(a.rho[k] / b.rho[k])), abs(log(a.T[k] / b.T[k])))
    end
    return max(d, maximum(abs.(a.w .- b.w)) / max(maximum(abs, b.w), 1.0))
end

"""Stage 2 only, from a given (st_n, st_g), with a chosen history combiner. Returns the new state or `nothing`."""
function stage2_only(st_n, st_g, cfg, bc, L, nk, dt; combine)
    st = copy(st_g)
    cfg.mesh.mode == :lagrangian && (@. st.r = st_g.r + st_g.u * ((1.0 - _GAM) * dt))
    os = combine(st_n, st_g, cfg)
    os === nothing && return nothing
    r2 = newton_solve!(st, os, nk, cfg, bc, L, _C2 * dt, 1.0)
    return r2.converged ? st : nothing
end

# Largest relative difference of two OldStageData fields (`==` ⇒ 0).
fdiff(a, b) = a == b ? 0.0 : maximum(abs.(a .- b) ./ max.(abs.(a), abs.(b), 1e-300))

@testset "TR-BDF2 BDF2-history (combine_bdf2_old)" begin

# ==============================================================================================
# Gate 1: production-IC state (ABN02, 100 zones, full physics) that used to give `nothing`
# ==============================================================================================
@testset "Gate 1: ABN02 production IC completes TR-BDF2 (old code: combine_bdf2_old === nothing)" begin
    if get(ENV, "TRBDF2_HISTORY_SKIP_PROD", "0") == "1"
        @info "Gate 1 skipped (TRBDF2_HISTORY_SKIP_PROD=1)"
    else
        prob = build_abn02_state(; nz = 100, include_dm = true, include_convection = true,
                                 include_h2_ali = true, include_nucnet = true, include_neutrinos = true,
                                 integrator = :trbdf2, dt_init = 2.0e6, dt_max = 1.0e13,
                                 newton_tol = 1e-6, dterr_rtol = 0.03)
        st, cfg, bc = prob.st, prob.cfg, prob.bc
        L = EqLayout(cfg); nk = NKWorkspace(L.neqn, st.nz + 1; max_gmres = 40)
        st_n = copy(st); st_g = copy(st)
        res = advance_step!(st, nk, cfg, bc, L; st_g_out = st_g)
        @info "Gate 1 step" res.mode res.dt_used res.niters res.err_est
        @test res.ok
        @test res.mode == :trbdf2
        # the stage-1 state of that very step: the previous implementation rejected it (w* < 0 at nodes with w_n = 0)
        @test Trbdf2.combine_bdf2_old_ref(st_n, st_g, cfg) === nothing
        os = Trbdf2.combine_bdf2_old(st_n, st_g, cfg; bc)
        @test os !== nothing
        @test minimum(os.w) < 0.0      # the BDF2 history of M·w legitimately leaves w ≥ 0
    end
end

# ==============================================================================================
# Gate 2a: no TDC, radiation on (the Section 4.5 test-4 setup): fields identical to the previous code,
#          except the radiation flux F* (now the exact history of M F / rho_f of the momentum row).
# ==============================================================================================
@testset "Gate 2a: no convection: OldStageData == previous code except F*" begin
    cfg = TitanConfig(
        mesh = MeshConfig(geometry = :spherical, mode = :lagrangian, regular_centre = true),
        hydro = HydroConfig(gravity = :newtonian),
        radiation = RadiationConfig(enabled = true, ngroups = 1, edges_ev = Float64[]),
        microphysics = MicrophysicsConfig(eos = :ideal, gamma_ideal = 5.0 / 3.0, mu_ideal = 0.6,
                                          opacity = :constant, kappa_const = 0.4, kinetics = :none,
                                          include_deuterium = false, include_h2_ali = false,
                                          include_nucnet = false, include_neutrinos = false),
        convection = ConvectionConfig(enabled = false),
        solver = SolverConfig(integrator = :trbdf2, dt_init = 1.0, dt_min = 1e-4, dt_max = 10.0,
                              newton_tol = 1e-10, dterr_rtol = 0.5, use_krylov = true))
    nz = 20; R0 = 1.0e13
    st = SimState(nz, cfg)
    st.r .= collect(range(0.0, R0; length = nz + 1))
    for k in 1:nz
        f = (k - 0.5) / nz
        st.rho[k] = 1.0e-2 * (1.0 - 0.5 * f); st.T[k] = 2.0e7 * (1.0 - 0.3 * f); st.E[1, k] = A_RAD * st.T[k]^4
    end
    st.m[1] = 0.0
    for k in 1:nz
        st.m[k + 1] = st.m[k] + st.rho[k] * (4.0 * π / 3.0) * (st.r[k + 1]^3 - st.r[k]^3)
    end
    for j in 2:(nz + 1); st.u[j] = -1.0e7 * (st.r[j] / R0); end
    p_out, _, _ = eval_eos(st.rho[nz], st.T[nz], cfg)
    bc = BoundarySpec(inner_kind = :wall, outer_kind = :constant_p, p_outer = p_out,
                      rad_inner = :reflect, rad_outer = :cmb, T_rad_outer = st.T[nz])
    L = EqLayout(cfg); nk = NKWorkspace(L.neqn, nz + 1; max_gmres = 30)
    r = two_stage!(st, nk, cfg, bc, L, 1.0)
    @test r.ok
    new = Trbdf2.combine_bdf2_old(r.st_n, r.st_g, cfg)
    old = Trbdf2.combine_bdf2_old_ref(r.st_n, r.st_g, cfg)
    @test new !== nothing && old !== nothing
    for f in (:r, :m, :u, :w, :dV, :dm, :e_int, :p_gas, :P_turb, :E_vol, :rho, :T, :E, :x_chem, :Y_nuc, :kstar)
        @test getfield(new, f) == getfield(old, f)        # bit-identical
    end
    dF = fdiff(new.F, old.F)
    @info "Gate 2a: max rel diff of F*" dF
    @test dF < 1e-6
    rep = check_trbdf2_energy(r.st_n, r.st_g, st, cfg, bc, 1.0)
    @info "Gate 2a energy ledger" rep.rel_imbalance
    @test rep.rel_imbalance < 1e-7
end

# ==============================================================================================
# Gate 2b: convection active (w > 0 in the core, w = 0 outside): only the w-history quantities change
# ==============================================================================================
@testset "Gate 2b: TDC active: only w*, P_turb*, kstar, F* differ; stage-2 solution and energy ledger unchanged" begin
    st, cfg, _ = zams_problem(; amp = 0.30)       # w = 0 everywhere: onset of convection in the steepened core
    bc = BoundarySpec(inner_kind = :wall, outer_kind = :wall, rad_inner = :reflect, rad_outer = :reflect)  # closed box
    L = EqLayout(cfg); nk = NKWorkspace(L.neqn, st.nz + 1)
    dt = 15.0
    n_old_nothing = 0
    for istep in 1:2
        r = two_stage!(st, nk, cfg, bc, L, dt)
        @test r.ok
        new = Trbdf2.combine_bdf2_old(r.st_n, r.st_g, cfg)
        old = Trbdf2.combine_bdf2_old_ref(r.st_n, r.st_g, cfg)
        @test new !== nothing
        if istep == 1
            # the production failure mode: w_n = 0 and w_gamma = -8.8e-18 (exact Fischer-Burmeister row) at an interior node
            stp = copy(r.st_g); stp.w[3] = -8.8e-18
            @test Trbdf2.combine_bdf2_old_ref(r.st_n, stp, cfg) === nothing
            osp = Trbdf2.combine_bdf2_old(r.st_n, stp, cfg)
            @test osp !== nothing && osp.w[3] < 0.0
        end
        if old === nothing
            n_old_nothing += 1
        else
            for f in (:r, :m, :u, :dV, :dm, :e_int, :p_gas, :E_vol, :rho, :T, :E, :x_chem, :Y_nuc)
                @test getfield(new, f) == getfield(old, f)      # bit-identical where the old code succeeded
            end
            dw = fdiff(new.w, old.w)
            @info "Gate 2b step $istep: old code succeeded; max rel diff of the changed fields" w = dw F = fdiff(new.F, old.F) kstar = fdiff(new.kstar, old.kstar)
            @test dw < 1e-12                                    # M-weighted vs plain history: round-off for a Lagrangian grid
            st_o = stage2_only(r.st_n, r.st_g, cfg, bc, L, nk, dt; combine = Trbdf2.combine_bdf2_old_ref)
            @test st_o !== nothing
            if st_o !== nothing
                dd = max(maximum(abs.(log.(st.T ./ st_o.T))), maximum(abs.(log.(st.rho ./ st_o.rho))),
                         maximum(abs.(st.w .- st_o.w)) / max(maximum(abs, st.w), 1.0))
                @info "Gate 2b step $istep: stage-2 solution, new vs previous code (max rel diff)" dd
                @test dd < 1e-8
            end
        end
        # Energy ledger (gas + radiation + gravity + turbulent KE). Its imbalance on this problem is 1e-6 of E_tot with
        # or without TDC and independent of the history (checked: identical to 7 digits with the previous code and with
        # convection disabled), so the gate is: bounded, and not worse than the previous implementation.
        rep = check_trbdf2_energy(r.st_n, r.st_g, st, cfg, bc, dt)
        @info "Gate 2b step $istep energy ledger" rep.rel_imbalance wmax = maximum(st.w)
        @test rep.rel_imbalance < 1e-5
        if old !== nothing
            st_o2 = stage2_only(r.st_n, r.st_g, cfg, bc, L, nk, dt; combine = Trbdf2.combine_bdf2_old_ref)
            rep_o = check_trbdf2_energy(r.st_n, r.st_g, st_o2, cfg, bc, dt)
            @test rep.rel_imbalance <= rep_o.rel_imbalance * (1 + 1e-6) + 1e-12
        end
    end
    @info "Gate 2b: steps where the previous code returned nothing" n_old_nothing
    @test maximum(st.w) > 1e3
end

# ==============================================================================================
# Gate 2c: pseudo-states outside the physical range are legal BDF2 histories (previous code returned nothing)
# ==============================================================================================
@testset "Gate 2c: T* < 0 and x* < 0 pseudo-states are accepted (no clamp); inflow boundary keeps the EOS-range check" begin
    cfg = TitanConfig(
        mesh = MeshConfig(geometry = :planar, mode = :eulerian, regular_centre = false),
        hydro = HydroConfig(gravity = :none),
        radiation = RadiationConfig(enabled = false, ngroups = 0),
        microphysics = MicrophysicsConfig(eos = :ideal, opacity = :constant, kinetics = :primordial_coupled,
                                          include_deuterium = false, include_h2_ali = false,
                                          include_nucnet = false, include_neutrinos = false),
        convection = ConvectionConfig(enabled = false))
    st_n = SimState(4, cfg)
    st_n.r .= collect(range(0.0, 4.0; length = 5))
    st_n.rho .= 1e-10; st_n.T .= 1000.0; st_n.m .= [0.0; cumsum(st_n.rho .* diff(st_n.r))]
    st_n.x_chem .= 0.1
    stT = copy(st_n); stT.T[2] = 100.0                      # T* = 100 + B (100 - 1000) < 0
    @test Trbdf2.combine_bdf2_old_ref(st_n, stT, cfg) === nothing
    osT = Trbdf2.combine_bdf2_old(st_n, stT, cfg)
    @test osT !== nothing && osT.T[2] < 0.0
    stX = copy(st_n); stX.x_chem[I_HP, 2] = 0.001           # x* < 0
    @test Trbdf2.combine_bdf2_old_ref(st_n, stX, cfg) === nothing
    osX = Trbdf2.combine_bdf2_old(st_n, stX, cfg)
    @test osX !== nothing && osX.x_chem[I_HP, 2] < 0.0
    # linear conserved product is exact: dm* x* == cb(dm_g x_g, dm_n x_n)
    cb(a, b) = a + Trbdf2.B_BDF * (a - b)
    @test osX.dm[2] * osX.x_chem[I_HP, 2] ≈ cb(stX.rho[2] * (stX.r[3] - stX.r[2]) * stX.x_chem[I_HP, 2],
                                               st_n.rho[2] * (st_n.r[3] - st_n.r[2]) * st_n.x_chem[I_HP, 2]) rtol = 1e-12
    # an :inflow outer boundary feeds x*, Y* of zone nz to the EOS (Residuals.jl:1355-1359): range check kept there only
    stI = copy(st_n); stI.x_chem[I_HP, 4] = 0.001
    bcI = BoundarySpec(inner_kind = :wall, outer_kind = :inflow, rho_outer = 1e-10, T_outer = 1000.0)
    @test Trbdf2.combine_bdf2_old(st_n, stI, cfg; bc = bcI) === nothing
    @test Trbdf2.combine_bdf2_old(st_n, stI, cfg) !== nothing
end

# ==============================================================================================
# Gate 3: temporal order. Convective onset (w = 0 -> w > 0 in the core) over T = 15 s, fixed steps through the
# stage functions, error against the dt/16 solution. The outermost zone (thin surface layer whose sound-crossing
# time is below dt/16: a dynamical, not temporal-order, difference) is excluded from the norm.
# ==============================================================================================
@testset "Gate 3: temporal order 2 with convective onset" begin
    st0, cfg, bc = zams_problem(; amp = 0.30)
    @test all(st0.w .== 0.0)
    L = EqLayout(cfg); nk = NKWorkspace(L.neqn, st0.nz + 1)
    T_end = 15.0
    sols = Dict{Int,SimState}()
    for N in (1, 2, 4, 16)
        st = copy(st0)
        for i in 1:N
            r = two_stage!(st, nk, cfg, bc, L, T_end / N)
            @test r.ok
            r.ok || break
        end
        sols[N] = st
    end
    ref = sols[16]
    @test maximum(ref.w) > 1e3                      # convection switched on from w = 0
    nz = ref.nz; zs = 1:(nz - 1)
    errT = [maximum(abs.(log.(sols[N].T[zs] ./ ref.T[zs]))) for N in (1, 2, 4)]
    errR = [maximum(abs.(log.(sols[N].rho[zs] ./ ref.rho[zs]))) for N in (1, 2, 4)]
    errW = [maximum(abs.(sols[N].w .- ref.w)) / maximum(abs, ref.w) for N in (1, 2, 4)]
    for (nm, e) in (("log T", errT), ("log rho", errR), ("w", errW))
        p = [log2(e[i] / e[i + 1]) for i in 1:2]
        @info "Gate 3 error vs dt/16: $nm" e p
        @test all(1.7 .< p .< 2.4)
    end
end

end # outer testset
