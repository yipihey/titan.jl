"""
TR-BDF2 (Bank et al. 1985) and θ / Backward-Euler time integrators with embedded
error control (`DTERR`) and clean `SimState` rollback for Titan.jl v2.

All nuclear burning (`Y_nuc`) and turbulent mixing (`x_chem`, `Y_nuc`) are solved
implicitly inside the coupled Newton rows (`Residuals.jl`) — ZERO post-step operator
splitting of `burn!` or `mix_field!`.
"""
module Trbdf2

using ..Constants: titan_pfor
using ..Config: TitanConfig
using ..State: SimState
using ..MeshMotion: is_spherical, zone_volume
using ..TDC: TDCPar, tdc_pturb
using ..NucNet: NS as NNUC_NS
using ..H2Levels: DEFAULT_H2_MODEL
using ..H2Lines: H2ALIWorkspace, solve_h2_ali!
using ..PrimordialNet: I_HP, I_H2, I_HEP, I_HEPP, I_DP, I_HD, species_densities
using ..Residuals: BoundarySpec, EqLayout, OldStageData, build_old_stage, eval_eos, state_lyman_cols
using ..NewtonKrylov: NKWorkspace, newton_solve!
using ..FreeEnergyEOS: EOSConvergenceError

# Bank et al. (1985) TR-BDF2 constants
const GAMMA = 2.0 - sqrt(2.0)
const A_BDF = 1.0 / (GAMMA * (2.0 - GAMMA))
const B_BDF = (1.0 - GAMMA)^2 / (GAMMA * (2.0 - GAMMA))
const C2    = (1.0 - GAMMA) / (2.0 - GAMMA)
const W_ERR = (1.0 - GAMMA) / 3.0

@inline _cb(y_gam::Float64, y_n::Float64) = y_gam + B_BDF * (y_gam - y_n)

"""
Build the combined BDF2 "old" state `y* = y_γ + B (y_γ - y_n)` on conserved quantities
(mass, gas internal energy, radiation energy, momentum, coupled chemical species `x_chem`,
coupled nuclear species `Y_nuc`, TDC turbulent velocity) plus the exact `kstar`
kinetic-energy compatibility term.

The stage-2 solve uses θ = 1, so `Residuals.residual!` reads the old stage ONLY through
the products it differences in time, each of which is LINEAR in a conserved quantity:
`dm`, `dm·e`, `dm·x`, `dm·Y`, `dV·E`, `M·u`, `M·w` (TDC row), `M·F/ρ_f` (radiation momentum),
`r`, `m`, plus the quadratic energy-bookkeeping terms `M·u²`, `M·w²` that `kstar` makes exact.
`y*` is the exact BDF2 history `cb(y_γ, y_n)` of each such product. It is a linear
extrapolation and need not be a physical state (`w*<0`, `x*∉(0,1)`, `T*<0` are all legal),
so NO positivity test is applied to it. The θ-blended fields `ρ, T, E, p, P_turb, w, u, r`
enter the residual as `θ·new + (1−θ)·old` and the `(1−θ)=0` term drops out at θ = 1.
The pseudo-state values of `T, E, p, P_turb` are therefore carried only for completeness.

The only rejections kept are those where a pseudo-state quantity is a DIVISOR or is fed to a
nonlinear function at θ = 1: `dm*`, `dV*` and `ρ_f*` must be non-zero (radiation momentum row divides by
`ρ_f* = ½(ρ*_{j-1}+ρ*_j)`), and, for an `:inflow` outer boundary (`bc` given) only, the composition of
zone `nz` is passed to the EOS, which needs `x ∈ (0,1)`, `Y ≥ 0`.
"""
function combine_bdf2_old(st_n::SimState, st_g::SimState, cfg::TitanConfig;
                          bc = nothing, old_n::Union{Nothing,OldStageData} = nothing)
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
        dV_s[k] = zone_volume(r_s[k], r_s[k + 1], sph)
        dV_s[k] != 0.0 || return nothing      # ρ* = dm*/dV* below
        isfinite(dV_s[k]) || return nothing
        dm_n[k] = st_n.rho[k] * dV_n[k]
        dm_g[k] = st_g.rho[k] * dV_g[k]
        dm_s[k] = _cb(dm_g[k], dm_n[k])
        (dm_s[k] != 0.0 && isfinite(dm_s[k])) || return nothing   # e*, x*, Y* = (dm·q)*/dm*
        rho_s[k] = dm_s[k] / dV_s[k]
    end

    NcHn_raw, NcHe1n_raw, NcHe2n_raw = old_n === nothing ? state_lyman_cols(st_n, cfg) : (nothing, nothing, nothing)
    NcHg_raw, NcHe1g_raw, NcHe2g_raw = state_lyman_cols(st_g, cfg)
    has_lym_n = NcHn_raw !== nothing
    has_lym_g = NcHg_raw !== nothing
    NcHn_v   = has_lym_n ? NcHn_raw::Vector{Float64}   : Float64[]
    NcHe1n_v = has_lym_n ? NcHe1n_raw::Vector{Float64} : Float64[]
    NcHe2n_v = has_lym_n ? NcHe2n_raw::Vector{Float64} : Float64[]
    NcHg_v   = has_lym_g ? NcHg_raw::Vector{Float64}   : Float64[]
    NcHe1g_v = has_lym_g ? NcHe1g_raw::Vector{Float64} : Float64[]
    NcHe2g_v = has_lym_g ? NcHe2g_raw::Vector{Float64} : Float64[]
    e_s = Vector{Float64}(undef, nz)
    p_s = Vector{Float64}(undef, nz)
    T_s = Vector{Float64}(undef, nz)
    titan_pfor(nz) do k
        Ygk = has_nuc ? view(st_g.Y_nuc, :, k) : nothing
        xgk = ns > 0 ? view(st_g.x_chem, :, k) : nothing
        Egk = ng > 0 ? view(st_g.E, :, k) : nothing
        if old_n !== nothing
            pn_k = old_n.p_gas[k]
            en_k = old_n.e_int[k]
        else
            Ynk = has_nuc ? view(st_n.Y_nuc, :, k) : nothing
            xnk = ns > 0 ? view(st_n.x_chem, :, k) : nothing
            Enk = ng > 0 ? view(st_n.E, :, k) : nothing
            pn_k, en_k, _ = eval_eos(st_n.rho[k], st_n.T[k], cfg; Y_nuc = Ynk, x_chem = xnk,
                                     E_g = Enk, dr = st_n.r[k + 1] - st_n.r[k],
                                     N_col_H   = has_lym_n ? NcHn_v[k]   : nothing,
                                     N_col_He1 = has_lym_n ? NcHe1n_v[k] : nothing,
                                     N_col_He2 = has_lym_n ? NcHe2n_v[k] : nothing)
        end
        pg_k, eg_k, _ = eval_eos(st_g.rho[k], st_g.T[k], cfg; Y_nuc = Ygk, x_chem = xgk,
                                 E_g = Egk, dr = st_g.r[k + 1] - st_g.r[k],
                                 N_col_H   = has_lym_g ? NcHg_v[k]   : nothing,
                                 N_col_He1 = has_lym_g ? NcHe1g_v[k] : nothing,
                                 N_col_He2 = has_lym_g ? NcHe2g_v[k] : nothing)
        me_s   = _cb(dm_g[k] * eg_k, dm_n[k] * en_k)
        e_s[k] = me_s / dm_s[k]
        p_s[k] = _cb(pg_k, pn_k)
        T_s[k] = _cb(st_g.T[k], st_n.T[k])   # unused at θ = 1 (weight 1−θ = 0); no sign requirement
    end

    inflow_out = bc !== nothing && bc.outer_kind == :inflow
    x_s = Matrix{Float64}(undef, ns, nz)
    for k in 1:nz
        for s in 1:ns
            mx = _cb(dm_g[k] * st_g.x_chem[s, k], dm_n[k] * st_n.x_chem[s, k])
            x_s[s, k] = mx / dm_s[k]
        end
        if inflow_out && k == nz
            # Only nonlinear use of old composition at θ = 1: EOS at the inflow boundary (Residuals.jl:1355-1359)
            for s in 1:ns
                (x_s[s, k] > 0.0 && x_s[s, k] < 1.0) || return nothing
            end
            if ns >= 4
                (x_s[I_HP, k] + x_s[I_H2, k] < 1.0) || return nothing
                (x_s[I_HEP, k] + x_s[I_HEPP, k] < 1.0) || return nothing
            end
            if ns >= 6
                (x_s[I_DP, k] + x_s[I_HD, k] < 1.0) || return nothing
            end
        end
    end

    Y_s = Matrix{Float64}(undef, ny, nz)
    for k in 1:nz, i in 1:ny
        mY = _cb(dm_g[k] * st_g.Y_nuc[i, k], dm_n[k] * st_n.Y_nuc[i, k])
        Y_s[i, k] = mY / dm_s[k]
        (inflow_out && k == nz && Y_s[i, k] < 0.0) && return nothing   # EOS at inflow boundary only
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

    # TDC: the w row is linear in the conserved M·w (tdc_F!: `mo*wo[k]`), the energy exchange in M·w²
    # (tdc_exchange: `mo*wo²`, made exact through `kstar`). w* is therefore the interface-mass-weighted
    # BDF2 history of M·w; it has no sign requirement (w_n = 0, w_γ ≥ 0 legitimately gives w* < 0).
    w_s = zeros(Float64, nz + 1)
    P_turb_s = zeros(Float64, nz)
    if cfg.convection.enabled
        par = TDCPar(α_p = 2.0 / 3.0, α_t = cfg.convection.alpha_t, α_D = cfg.convection.alpha_d)
        w_s[1]      = _cb(st_g.w[1], st_n.w[1])
        w_s[nz + 1] = _cb(st_g.w[nz + 1], st_n.w[nz + 1])
        for j in 2:nz
            Mn = 0.5 * (dm_n[j - 1] + dm_n[j])
            Mg = 0.5 * (dm_g[j - 1] + dm_g[j])
            Ms = 0.5 * (dm_s[j - 1] + dm_s[j])
            Ms != 0.0 || return nothing           # w* = (M w)*/M*
            w_s[j] = _cb(Mg * st_g.w[j], Mn * st_n.w[j]) / Ms
        end
        for k in 1:nz
            Ptn = tdc_pturb(st_n.w[k], st_n.w[k + 1], st_n.rho[k], par)
            Ptg = tdc_pturb(st_g.w[k], st_g.w[k + 1], st_g.rho[k], par)
            P_turb_s[k] = _cb(Ptg, Ptn)     # linear history, like p_s (unused at θ = 1)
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
            Ev = _cb(st_g.E[g, k] * dV_g[k], st_n.E[g, k] * dV_n[k])   # linear conserved (E dV)*; no sign requirement
            E_vol_s[g, k] = Ev
            E_s[g, k]     = Ev / dV_s[k]
        end
        F_s[g, 1]      = _cb(st_g.F[g, 1], st_n.F[g, 1])
        F_s[g, nz + 1] = _cb(st_g.F[g, nz + 1], st_n.F[g, nz + 1])
        # Radiation momentum row differences q = M_j F / ρ_f (Residuals.jl:1820): F* is chosen so that
        # M* F* / ρ_f* = cb(q_g, q_n) exactly.
        for j in 2:nz
            Mn = 0.5 * (dm_n[j - 1] + dm_n[j])
            Mg = 0.5 * (dm_g[j - 1] + dm_g[j])
            Ms = 0.5 * (dm_s[j - 1] + dm_s[j])
            rfn = 0.5 * (st_n.rho[j - 1] + st_n.rho[j])
            rfg = 0.5 * (st_g.rho[j - 1] + st_g.rho[j])
            rfs = 0.5 * (rho_s[j - 1] + rho_s[j])
            (rfs != 0.0 && Ms != 0.0 && isfinite(rfs)) || return nothing   # divisor in the radiation momentum row
            F_s[g, j] = _cb(Mg * st_g.F[g, j] / rfg, Mn * st_n.F[g, j] / rfn) * rfs / Ms
        end
    end

    return OldStageData(r_s, m_s, u_s, w_s, dV_s, dm_s, e_s, p_s, P_turb_s, E_vol_s, F_s,
                        rho_s, T_s, E_s, x_s, Y_s, kstar)
end

"""
Estimate normalized step error `err_norm` from `(y_n, y_γ, y_{n+1})` using the
second divided difference (curvatures in ρ, T, u, E_g, x_chem, Y_nuc, w).
Values ≤ 1 meet `dterr_rtol`.
"""
function estimate_error(st_n::SimState, st_g::SimState, st_1::SimState, cfg::TitanConfig)
    rtol = cfg.solver.dterr_rtol
    nz   = st_n.nz
    ng   = st_n.ngroups
    ns   = st_n.nspecies
    ny   = st_n.nnuc
    has_nuc = ny == NNUC_NS
    emax = 0.0
    inv_g  = 1.0 / GAMMA
    inv_1g = 1.0 / (1.0 - GAMMA)
    fac    = (1.0 - GAMMA) / 3.0

    @inbounds for k in 1:nz
        e_rho = fac * abs((log(st_1.rho[k]) - log(st_g.rho[k])) * inv_1g -
                          (log(st_g.rho[k]) - log(st_n.rho[k])) * inv_g) / rtol
        e_T   = fac * abs((log(st_1.T[k])   - log(st_g.T[k]))   * inv_1g -
                          (log(st_g.T[k])   - log(st_n.T[k]))   * inv_g) / rtol
        emax = max(emax, e_rho, e_T)
        if ng > 0
            Etot_1 = 0.0
            for g in 1:ng; Etot_1 += st_1.E[g, k]; end
            efloor = 1.0e-5 * max(Etot_1, 1.0e-30)
            for g in 1:ng
                esc = max(st_1.E[g, k], st_g.E[g, k], st_n.E[g, k], efloor)
                e_E = fac * abs((st_1.E[g, k] - st_g.E[g, k]) * inv_1g -
                                (st_g.E[g, k] - st_n.E[g, k]) * inv_g) / (rtol * esc)
                emax = max(emax, e_E)
            end
        end
        if ns > 0
            for s in 1:ns
                xsc = max(st_1.x_chem[s, k], st_g.x_chem[s, k], st_n.x_chem[s, k], 1e-4)
                e_x = fac * abs((st_1.x_chem[s, k] - st_g.x_chem[s, k]) * inv_1g -
                                (st_g.x_chem[s, k] - st_n.x_chem[s, k]) * inv_g) / (rtol * xsc)
                emax = max(emax, e_x)
            end
        end
        if cfg.microphysics.include_nucnet && has_nuc
            for i in 1:ny
                ysc = max(st_1.Y_nuc[i, k], st_g.Y_nuc[i, k], st_n.Y_nuc[i, k], 1e-4)
                e_y = fac * abs((st_1.Y_nuc[i, k] - st_g.Y_nuc[i, k]) * inv_1g -
                                (st_g.Y_nuc[i, k] - st_n.Y_nuc[i, k]) * inv_g) / (rtol * ysc)
                emax = max(emax, e_y)
            end
        end
    end
    cs_z = Vector{Float64}(undef, nz)
    if nz >= 2
        titan_pfor(nz) do k
            Yk = has_nuc ? view(st_1.Y_nuc, :, k) : nothing
            xk = ns > 0 ? view(st_1.x_chem, :, k) : nothing
            _, _, cs_z[k] = eval_eos(st_1.rho[k], st_1.T[k], cfg; Y_nuc = Yk, x_chem = xk)
        end
    end
    @inbounds for j in 2:nz
        cs_j = max(cs_z[j - 1], cs_z[j])
        usc = max(abs(st_1.u[j]), abs(st_g.u[j]), abs(st_n.u[j]), cs_j, 1e-10)
        e_u = fac * abs((st_1.u[j] - st_g.u[j]) * inv_1g -
                        (st_g.u[j] - st_n.u[j]) * inv_g) / (rtol * usc)
        emax = max(emax, e_u)
        if cfg.convection.enabled
            wsc = max(abs(st_1.w[j]), abs(st_g.w[j]), abs(st_n.w[j]), 1.0e-2 * cs_j, cfg.convection.w_floor * cs_j, 1e-10)
            e_w = fac * abs((st_1.w[j] - st_g.w[j]) * inv_1g -
                            (st_g.w[j] - st_n.w[j]) * inv_g) / (rtol * wsc)
            emax = max(emax, e_w)
        end
    end
    return emax
end

"""
Optional post-step H₂ ro-vibrational ALI warm-start update (nuclear burning and turbulent
mixing are solved implicitly inside `Residuals.residual!`, never operator-split here!).
"""
function _post_step_diagnostics!(st::SimState, cfg::TitanConfig)
    nz = st.nz
    if cfg.microphysics.include_h2_ali && st.nh2lev == length(DEFAULT_H2_MODEL.levels) && st.nspecies >= 4
        ws = H2ALIWorkspace(nz, DEFAULT_H2_MODEL)
        copyto!(ws.pops, st.h2_pops)
        nH  = Vector{Float64}(undef, nz); nH2 = Vector{Float64}(undef, nz)
        nHe = Vector{Float64}(undef, nz); nHp = Vector{Float64}(undef, nz)
        ne  = Vector{Float64}(undef, nz); chi_c = zeros(Float64, nz)
        X = cfg.microphysics.x_primordial; Y = cfg.microphysics.y_primordial
        for k in 1:nz
            sp = species_densities(st.rho[k], X, Y, st.x_chem[I_HP, k], st.x_chem[I_H2, k],
                                   st.x_chem[I_HEP, k], st.x_chem[I_HEPP, k])
            nH[k] = sp.nH; nH2[k] = sp.nH2; nHe[k] = sp.nHe; nHp[k] = sp.nHp; ne[k] = sp.ne
            chi_c[k] = 1e-45 * sp.nH2 * sp.nH2
        end
        solve_h2_ali!(ws, st.r, st.T, nH, nH2, nHe, nHp, ne, chi_c;
                      u = st.u, T_cmb = cfg.radiation.t_cmb, max_iter = 6, warm_start = true)
        copyto!(st.h2_pops, ws.pops)
    end
    return st
end

"""
Hydrostatic-safe physical timestep bound for pure `:lagrangian` mesh motion:

    dt_phys = c_vol * min_{k: compressing} min(V_k / (-dV_k/dt), Δr_k / (u_k - u_{k+1}))

with `c_vol = 0.40` (at most 40% Lagrangian cell volume/width compression per step).

- Identically `Inf` in `:eulerian`, `:prescribed`, and `:adaptive` ALE modes.
- Identically `Inf` in static or expanding zones (`dV_k/dt ≥ 0`), and `~ t_KH` (`10¹⁰–10¹² s`)
  inside quasi-hydrostatic stellar interiors of any mass (`10⁻³–10⁵ M☉`), so it never throttles
  late accretion-shock or big-star Kelvin–Helmholtz / nuclear integrations.
- During self-similar free-fall collapse or when a `:lagrangian` shell enters a standing accretion
  shock, prevents `dt_next` from overshooting the Lagrangian cell-inversion / truncation threshold.
"""
const LAGRANGIAN_CVOL = 0.40

function _lagrangian_dt_phys(st::SimState, cfg::TitanConfig, bc::BoundarySpec; c_vol::Float64 = LAGRANGIAN_CVOL)
    cfg.mesh.mode == :lagrangian || return Inf
    nz  = st.nz
    sph = is_spherical(cfg.mesh)
    fix_in  = cfg.mesh.regular_centre || bc.inner_kind == :wall
    fix_out = bc.outer_kind in (:wall, :inflow)
    dt_p = Inf
    @inbounds for k in 1:nz
        r1 = st.r[k]
        r2 = st.r[k + 1]
        dr = r2 - r1
        dr > 0.0 || continue
        u1 = (k == 1  && fix_in)  ? 0.0 : st.u[k]
        u2 = (k == nz && fix_out) ? 0.0 : st.u[k + 1]
        du_comp = u1 - u2
        if du_comp > 0.0
            dt_dr = c_vol * (dr / du_comp)
            dt_dr < dt_p && (dt_p = dt_dr)
        end
        if sph
            dV_comp = 4.0 * π * (r1 * r1 * u1 - r2 * r2 * u2)
            if dV_comp > 0.0
                V = zone_volume(r1, r2, true)
                dt_v = c_vol * (V / dV_comp)
                dt_v < dt_p && (dt_p = dt_v)
            end
        end
    end
    return dt_p
end

function _predict_lagrangian!(st_p::SimState, st_0::SimState, cfg::TitanConfig, bc::BoundarySpec, dt_s::Float64)
    cfg.mesh.mode == :lagrangian || return nothing
    nz = st_0.nz; nb = nz + 1
    @inbounds for j in 1:nb
        if j == 1 && (cfg.mesh.regular_centre || bc.inner_kind == :wall)
            st_p.r[1] = st_0.r[1]
        elseif j == nb && bc.outer_kind in (:wall, :inflow)
            st_p.r[nb] = st_0.r[nb]
        else
            st_p.r[j] = st_0.r[j] + st_0.u[j] * dt_s
        end
    end
    @inbounds for k in 1:nz
        if !(st_p.r[k + 1] > st_p.r[k])
            copyto!(st_p.r, st_0.r)
            return nothing
        end
    end
    return nothing
end

"""
Advance `st` by one accepted time step (with automatic retry halving, BE fallback on
TR-BDF2 shock stiffness or non-positive BDF2 extrapolation, and error-controlled `dt_next`).
Nuclear burning and turbulent mixing are integrated fully implicitly inside every Newton solve.
"""
@inline function _flush_rejects!(st::SimState, nn::Int, ne::Int)
    st.ctrl.n_reject_newton += nn
    st.ctrl.n_reject_err += ne
    return nothing
end

function advance_step!(st::SimState, nk::NKWorkspace, cfg::TitanConfig, bc::BoundarySpec,
                       L::EqLayout; dt_cap::Float64 = Inf, u_grid_prescribed = nothing,
                       evolve_composition::Bool = true,
                       trace_x_weight::Float64 = 1e-8,
                       underflow_guard::Float64 = 1e-250,
                       st_g_out::Union{Nothing,SimState} = nothing)
    st_n = copy(st)
    st_g = copy(st)
    dt_phys0 = _lagrangian_dt_phys(st, cfg, bc)
    dt = min(st.dt_next, cfg.solver.dt_max, dt_cap, dt_phys0)
    dt = max(dt, cfg.solver.dt_min)
    # `copyto!(st, st_n)` rollbacks restore `st.ctrl` too, so rejections are counted locally and added on exit
    nrej_newton = 0
    nrej_err = 0

    for _ in 1:cfg.solver.max_retries
        use_be = (cfg.solver.integrator == :be) || (st.ctrl.be_fallback_left > 0)

        # An EOS non-convergence (`EOSConvergenceError`, thrown anywhere inside the stage Newton solves,
        # the BDF2 old-stage build or the error estimate) is a step rejection: it takes the SAME retry path
        # as a failed Newton solve (state rollback, `n_reject_newton`, `dt *= 0.5`). Everything else propagates.
        try
            if !use_be
                copyto!(st_g, st_n)
                old_n = build_old_stage(st_n, cfg)
                _predict_lagrangian!(st_g, st_n, cfg, bc, GAMMA * dt)
                res1 = newton_solve!(st_g, old_n, nk, cfg, bc, L, GAMMA * dt, 0.5;
                                     u_grid_prescribed, trace_x_weight, underflow_guard)

                if res1.converged
                    copyto!(st, st_g)
                    _predict_lagrangian!(st, st_g, cfg, bc, (1.0 - GAMMA) * dt)
                    old_s = combine_bdf2_old(st_n, st_g, cfg; bc, old_n)
                    if old_s !== nothing
                        res2 = newton_solve!(st, old_s, nk, cfg, bc, L, C2 * dt, 1.0;
                                             u_grid_prescribed, trace_x_weight, underflow_guard,
                                             allow_cross_stage_reuse = (res1.niters <= 8 && res1.ncauchy == 0))

                        if res2.converged
                            err = estimate_error(st_n, st_g, st, cfg)
                            if err <= 1.2 || dt <= cfg.solver.dt_min * 1.01
                                evolve_composition && _post_step_diagnostics!(st, cfg)
                                st_g_out !== nothing && copyto!(st_g_out, st_g)
                                st.step += 1
                                st.time += dt
                                st.dt    = dt
                                fac_max  = nrej_newton > 0 ? 1.0 : 1.5
                                fac = err > 0.0 ? clamp(0.9 * err^(-0.5), 0.5, fac_max) : fac_max
                                dt_phys_next = _lagrangian_dt_phys(st, cfg, bc)
                                st.dt_next = clamp(min(dt * fac, dt_phys_next), cfg.solver.dt_min, cfg.solver.dt_max)
                                st.ctrl.dt_prev  = dt
                                st.ctrl.err_prev = err
                                st.ctrl.n_accept += 1
                                _flush_rejects!(st, nrej_newton, nrej_err)
                                return (ok = true, dt_used = dt, mode = :trbdf2,
                                        niters = res1.niters + res2.niters, err_est = err)
                            else
                                copyto!(st, st_n)
                                nrej_err += 1
                                fac = clamp(0.8 * err^(-0.5), 0.2, 0.7)
                                dt = max(dt * fac, cfg.solver.dt_min)
                                continue
                            end
                        end
                    end
                end

                copyto!(st, st_n)
                _predict_lagrangian!(st, st_n, cfg, bc, dt)
                res_be = newton_solve!(st, old_n, nk, cfg, bc, L, dt, 1.0;
                                       u_grid_prescribed, trace_x_weight, underflow_guard)
                if res_be.converged
                    evolve_composition && _post_step_diagnostics!(st, cfg)
                    st.step += 1
                    st.time += dt
                    st.dt    = dt
                    dt_phys_next = _lagrangian_dt_phys(st, cfg, bc)
                    st.dt_next = clamp(min(dt * (nrej_newton > 0 ? 1.0 : 1.15), dt_phys_next), cfg.solver.dt_min, cfg.solver.dt_max)
                    st.ctrl.dt_prev = dt
                    st.ctrl.be_fallback_left = 3
                    st.ctrl.n_accept += 1
                    _flush_rejects!(st, nrej_newton, nrej_err)
                    return (ok = true, dt_used = dt, mode = :be_fallback,
                            niters = res_be.niters, err_est = 0.0)
                end
            else
                copyto!(st, st_n)
                old_n = build_old_stage(st_n, cfg)
                θ = cfg.solver.integrator == :be ? cfg.solver.theta_be : 1.0
                _predict_lagrangian!(st, st_n, cfg, bc, dt)
                res_be = newton_solve!(st, old_n, nk, cfg, bc, L, dt, θ;
                                       u_grid_prescribed, trace_x_weight, underflow_guard)
                if res_be.converged
                    evolve_composition && _post_step_diagnostics!(st, cfg)
                    st.step += 1
                    st.time += dt
                    st.dt    = dt
                    relchg = 0.0
                    @inbounds for k in 1:st.nz
                        relchg = max(relchg, abs(log(st.rho[k] / st_n.rho[k])), abs(log(st.T[k] / st_n.T[k])))
                    end
                    fac_be_max = nrej_newton > 0 ? 1.0 : 1.35
                    fac = relchg > 0.0 ? clamp(0.05 / relchg, 0.5, fac_be_max) : fac_be_max
                    dt_phys_next = _lagrangian_dt_phys(st, cfg, bc)
                    st.dt_next = clamp(min(dt * fac, dt_phys_next), cfg.solver.dt_min, cfg.solver.dt_max)
                    st.ctrl.dt_prev = dt
                    st.ctrl.be_fallback_left = max(0, st.ctrl.be_fallback_left - 1)
                    st.ctrl.n_accept += 1
                    _flush_rejects!(st, nrej_newton, nrej_err)
                    return (ok = true, dt_used = dt, mode = :be,
                            niters = res_be.niters, err_est = relchg)
                end
            end
        catch e
            e isa EOSConvergenceError || rethrow()
        end

        copyto!(st, st_n)
        nrej_newton += 1
        dt *= 0.5
        if dt < cfg.solver.dt_min
            _flush_rejects!(st, nrej_newton, nrej_err)
            return (ok = false, dt_used = dt, mode = :failed, niters = 0, err_est = Inf)
        end
    end
    copyto!(st, st_n)
    _flush_rejects!(st, nrej_newton, nrej_err)
    return (ok = false, dt_used = dt, mode = :max_retries, niters = 0, err_est = Inf)
end

export GAMMA, A_BDF, B_BDF, C2, combine_bdf2_old, estimate_error, advance_step!

end # module Trbdf2
