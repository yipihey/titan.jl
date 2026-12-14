"""
TR-BDF2 (Bank et al. 1985) and θ / Backward-Euler time integrators with embedded
error control (`DTERR`) and clean `SimState` rollback for Titan.jl v2.

All nuclear burning (`Y_nuc`) and turbulent mixing (`x_chem`, `Y_nuc`) are solved
implicitly inside the coupled Newton rows (`Residuals.jl`) — ZERO post-step operator
splitting of `burn!` or `mix_field!`.
"""
module Trbdf2

using ..Constants: A_RAD, M_SUN, titan_pfor
using ..Config: TitanConfig
using ..State: SimState
using ..MeshMotion: is_spherical, zone_volume, adaptive_grid_velocity
using ..MultigroupRad: planck_group_fracs!
using ..TDC: TDCPar, tdc_pturb
using ..NucNet: NS as NNUC_NS, AA as NUC_AA, I_P, I_D, I_HE3, I_HE4
using ..H2Levels: DEFAULT_H2_MODEL
using ..H2Lines: H2ALIWorkspace, solve_h2_ali!
using ..PrimordialNet: I_HP, I_H2, I_HEP, I_HEPP, I_DP, I_HD, D_OVER_H, species_densities
using ..Residuals: BoundarySpec, EqLayout, OldStageData, _lte_tab_for, build_old_stage, eval_eos, state_lyman_cols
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
function estimate_error(st_n::SimState, st_g::SimState, st_1::SimState, cfg::TitanConfig; dt::Float64 = 0.0)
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

    p_z     = zeros(Float64, nz)
    cs_z    = Vector{Float64}(undef, nz)
    eint_z  = zeros(Float64, nz)
    lrad_on = ng > 0 && cfg.radiation.enabled
    sph     = is_spherical(cfg.mesh)
    if nz >= 2 || lrad_on
        lte_tab = _lte_tab_for(cfg, st_1)
        titan_pfor(nz) do k
            Yk = has_nuc ? view(st_1.Y_nuc, :, k) : nothing
            xk = ns > 0 ? view(st_1.x_chem, :, k) : nothing
            p_z[k], eint_z[k], cs_z[k] = eval_eos(st_1.rho[k], st_1.T[k], cfg; Y_nuc = Yk, x_chem = xk, lte_tab)
        end
    end

    # Mass-weight subsonic acoustic oscillations deep inside `< 1% M_hs` inner spherical Eulerian zones
    # (while leaving nuclear burning `e_y`, supersonic/transonic flows, optically thin collapse, and `>= 1% M_hs`
    # zones at full weight `1.0`).
    w_core = ones(Float64, nz)
    if sph && nz >= 2
        M_hs = 0.0
        @inbounds for k in 1:nz
            drk = max(st_1.r[k + 1] - st_1.r[k], 0.0)
            uk  = max(abs(st_1.u[k]), abs(st_1.u[k + 1]), abs(st_g.u[k]), abs(st_g.u[k + 1]))
            if st_1.T[k] >= 2500.0 && st_1.rho[k] * drk >= 1.0 && uk < 0.20 * max(cs_z[k], 1.0e-10)
                M_hs += max(st_1.m[k + 1] - st_1.m[k], 0.0)
            end
        end
        if M_hs > 0.0
            m_ref = 1.0e-2 * M_hs
            @inbounds for k in 1:nz
                drk = max(st_1.r[k + 1] - st_1.r[k], 0.0)
                uk  = max(abs(st_1.u[k]), abs(st_1.u[k + 1]), abs(st_g.u[k]), abs(st_g.u[k + 1]))
                if st_1.m[k + 1] < m_ref && st_1.T[k] >= 2500.0 && st_1.rho[k] * drk >= 1.0 && uk < 0.20 * max(cs_z[k], 1.0e-10)
                    w_core[k] = clamp(sqrt(max(st_1.m[k + 1], 0.0) / m_ref), 0.05, 1.0)
                end
            end
            # Symmetric tenuous-shell mass weighting for `< 0.2% M_hs` deeply optically thick ionized subsurface
            # stellar layers (exterior ionized column `Σ_{m≥k} ρ_m Δr_m >= 8 g cm⁻²` across contiguous `T >= 9500 K`)
            # of massive stars (`M_hs >= 10 M_☉`), preventing 10⁻⁵ M_* super-Eddington He II subsurface cavity
            # pulsations from collapsing global KH/nuclear timesteps while keeping photospheres, H II ionization fronts,
            # and outer envelopes at full weight `1.0`.
            if M_hs >= 10.0 * M_SUN
                k_ion = 0
                @inbounds for k in 1:nz
                    if st_1.T[k] >= 9500.0
                        k_ion = k
                    else
                        break
                    end
                end
                k_opt = 0
                col_ext = 0.0
                @inbounds for k in k_ion:-1:1
                    col_ext += st_1.rho[k] * max(st_1.r[k + 1] - st_1.r[k], 0.0)
                    if col_ext >= 8.0
                        k_opt = k
                        break
                    end
                end
                if k_opt >= 2
                    M_opt = st_1.m[k_opt + 1]
                    m_sub_ref = 2.0e-3 * M_hs
                    @inbounds for k in 1:k_opt
                        dm_ext = max(M_opt - st_1.m[k], 0.0)
                        dm_loc = max(st_1.m[k + 1] - st_1.m[k], 0.0)
                        if dm_ext < m_sub_ref
                            w_sub = clamp(sqrt(min(dm_ext, 4.0 * dm_loc) / m_sub_ref), 0.02, 1.0)
                            w_core[k] = min(w_core[k], w_sub)
                        end
                    end
                end
            end
        end
    end

    @inbounds for k in 1:nz
        wc = w_core[k]
        e_rho = wc * fac * abs((log(st_1.rho[k]) - log(st_g.rho[k])) * inv_1g -
                               (log(st_g.rho[k]) - log(st_n.rho[k])) * inv_g) / rtol
        e_T   = wc * fac * abs((log(st_1.T[k])   - log(st_g.T[k]))   * inv_1g -
                               (log(st_g.T[k])   - log(st_n.T[k]))   * inv_g) / rtol
        emax = max(emax, e_rho, e_T)
        if ng > 0
            Etot_1 = 0.0
            for g in 1:ng; Etot_1 += st_1.E[g, k]; end
            efloor = 5.0e-2 * max(Etot_1, 1.0e-30)
            w_rad = 1.0
            if lrad_on
                Tk  = st_1.T[k]
                ρk  = st_1.rho[k]
                drk = max(st_1.r[k + 1] - st_1.r[k], 0.0)
                egas_th = max(ρk * eint_z[k], 1.5 * max(p_z[k], 0.0))
                f_therm = Etot_1 / max(Etot_1 + egas_th, 1.0e-30)
                Elte = A_RAD * (Tk * Tk)^2
                if Tk >= 2500.0 && ρk * drk >= 1.0 && Elte > 0.0 && (0.05 * Elte <= Etot_1 <= 20.0 * Elte)
                    w_rad = f_therm
                elseif dt > 0.0 && drk > 0.0
                    Fk_in  = 0.0
                    Fk_out = 0.0
                    for g in 1:ng
                        Fk_in  += abs(st_1.F[g, k])
                        Fk_out += abs(st_1.F[g, k + 1])
                    end
                    F_abs = max(Fk_in, Fk_out)
                    if F_abs > 0.0
                        eta_mem = min(1.0, (drk * Etot_1) / (dt * F_abs))
                        w_rad = max(f_therm, eta_mem)
                    end
                end
            end
            for g in 1:ng
                l1 = log(st_1.E[g, k] + efloor)
                lg = log(st_g.E[g, k] + efloor)
                ln = log(st_n.E[g, k] + efloor)
                e_E = wc * w_rad * fac * abs((l1 - lg) * inv_1g - (lg - ln) * inv_g) / rtol
                emax = max(emax, e_E)
            end
        end
        if ns > 0
            for s in 1:ns
                xflr = s <= 4 ? 5.0e-2 : 0.50
                lx1 = log(st_1.x_chem[s, k] + xflr)
                lxg = log(st_g.x_chem[s, k] + xflr)
                lxn = log(st_n.x_chem[s, k] + xflr)
                e_x = wc * fac * abs((lx1 - lxg) * inv_1g - (lxg - lxn) * inv_g) / rtol
                emax = max(emax, e_x)
            end
        end
        if cfg.microphysics.include_nucnet && has_nuc
            for i in 1:ny
                ly1 = log(st_1.Y_nuc[i, k] + 1.0e-2)
                lyg = log(st_g.Y_nuc[i, k] + 1.0e-2)
                lyn = log(st_n.Y_nuc[i, k] + 1.0e-2)
                e_y = fac * abs((ly1 - lyg) * inv_1g - (lyg - lyn) * inv_g) / rtol
                emax = max(emax, e_y)
            end
        end
    end
    @inbounds for j in 2:nz
        cs_j = max(cs_z[j - 1], cs_z[j])
        usc = max(abs(st_1.u[j]), abs(st_g.u[j]), abs(st_n.u[j]), cs_j, 1e-10)
        wc_f = min(w_core[j - 1], w_core[j]) == 1.0 ? max(w_core[j - 1], w_core[j]) : 0.5 * (w_core[j - 1] + w_core[j])
        e_u = wc_f * fac * abs((st_1.u[j] - st_g.u[j]) * inv_1g -
                               (st_g.u[j] - st_n.u[j]) * inv_g) / (rtol * usc)
        emax = max(emax, e_u)
        if cfg.convection.enabled
            wsc = max(abs(st_1.w[j]), abs(st_g.w[j]), abs(st_n.w[j]), cs_j, cfg.convection.w_floor * cs_j, 1e-10)
            e_w = wc_f * fac * abs((st_1.w[j] - st_g.w[j]) * inv_1g -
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
        inc_D = cfg.microphysics.include_deuterium && st.nspecies >= 6
        has_y = st.nnuc == NNUC_NS
        for k in 1:nz
            X_k = has_y ? (NUC_AA[I_P] * st.Y_nuc[I_P, k] + NUC_AA[I_D] * st.Y_nuc[I_D, k]) : X
            Y_k = has_y ? (NUC_AA[I_HE3] * st.Y_nuc[I_HE3, k] + NUC_AA[I_HE4] * st.Y_nuc[I_HE4, k]) : Y
            doh_k = (has_y && inc_D) ? Residuals._doh_from_yp_yd(st.Y_nuc[I_P, k], st.Y_nuc[I_D, k]) : D_OVER_H
            xDp_k = inc_D ? st.x_chem[I_DP, k] : 0.0
            xHD_k = inc_D ? st.x_chem[I_HD, k] : 0.0
            sp = species_densities(st.rho[k], X_k, Y_k, st.x_chem[I_HP, k], st.x_chem[I_H2, k],
                                   st.x_chem[I_HEP, k], st.x_chem[I_HEPP, k];
                                   xDp = xDp_k, xHD = xHD_k, include_D = inc_D, d_over_h = doh_k)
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

function _convective_wakeup_dt_cap(st_n::SimState, st_1::SimState, cfg::TitanConfig, dt::Float64)
    cfg.convection.enabled || return Inf
    nz = st_1.nz
    nz >= 2 || return Inf
    wmax_n = 0.0
    wmax_1 = 0.0
    @inbounds for j in 2:nz
        st_n.w[j] > wmax_n && (wmax_n = st_n.w[j])
        st_1.w[j] > wmax_1 && (wmax_1 = st_1.w[j])
    end
    wmax_1 > 1.50 * max(wmax_n, 1.0e-10) || return Inf
    dt_c = Inf
    @inbounds for j in 2:nz
        w1 = st_1.w[j]
        w1 >= 0.80 * wmax_1 || continue
        Tj = max(st_1.T[j - 1], st_1.T[j], 1.0)
        cs_est = 1.5e4 * sqrt(Tj)
        wmax_n < 0.02 * cs_est || continue
        w_thr  = max(6.0e-4 * cs_est, 6.0 * cfg.convection.w_floor * cs_est)
        w1 > w_thr || continue
        wn = max(st_n.w[j], 0.5 * w_thr)
        if w1 > 1.50 * wn
            lg = log(w1 / wn)
            dt_g = dt * clamp(0.80 / lg, 0.35, 1.0)
            dt_g < dt_c && (dt_c = dt_g)
        end
    end
    return dt_c
end

"""
Smooth temperature-change predictor cap across the steep primordial H⁻ / H-recombination
photospheric opacity cliff (`2,800 K <= T <= 11,000 K`, where `|∂ln κ_R / ∂ln T| ~ 10–15`
at photospheric densities `ρ >= 1e-11 g cm⁻³` and column `ρ Δr >= 100 g cm⁻²`).

Prevents high-branch steps from jumping blindly across the entire H⁻ opacity turn-on
(or inward KH photosphere retreat) and suffering multi-retry Newton failures, while returning
`Inf` in tenuous H II breakout envelopes, hot interiors, and cold collapse zones.
"""
function _thermal_cliff_dt_cap(st_n::SimState, st_1::SimState, cfg::TitanConfig, dt::Float64)
    (cfg.radiation.enabled && dt > 0.0) || return Inf
    nz = st_1.nz
    is_eul = cfg.mesh.mode != :lagrangian
    dt_c = Inf
    @inbounds for k in 1:nz
        ρ1 = st_1.rho[k]
        ρ1 >= 1.0e-12 || continue
        drk = st_1.r[k + 1] - st_1.r[k]
        (drk > 0.0 && ρ1 * drk >= 20.0) || continue
        T0 = st_n.T[k]
        T1 = st_1.T[k]
        (T0 > 0.0 && T1 > 0.0) || continue
        (max(T0, T1) >= 2800.0 && min(T0, T1) <= 25000.0) || continue
        dlnT = abs(log(T1 / T0))
        if dlnT > 0.22
            dt_k = max(0.22 * dt / dlnT, 0.25 * dt)
            dt_k < dt_c && (dt_c = dt_k)
        end
        if is_eul && st_1.u[k] > st_1.u[k + 1] && st_n.rho[k] > 0.0
            dlnρ = abs(log(ρ1 / st_n.rho[k]))
            if dlnρ > 0.35
                dt_r = max(0.35 * dt / dlnρ, 0.25 * dt)
                dt_r < dt_c && (dt_c = dt_r)
            end
        end
    end
    return dt_c
end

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
    sph = is_spherical(cfg.mesh)
    lte_tab = _lte_tab_for(cfg, st_0)

    p0     = Vector{Float64}(undef, nz)
    e0     = Vector{Float64}(undef, nz)
    cs0    = Vector{Float64}(undef, nz)
    eos_ok = Vector{Bool}(undef, nz)
    titan_pfor(nz) do k
        Yk = st_0.nnuc == NNUC_NS ? view(st_0.Y_nuc, :, k) : nothing
        xk = st_0.nspecies > 0 ? view(st_0.x_chem, :, k) : nothing
        try
            pk, ek, csk = eval_eos(st_0.rho[k], st_0.T[k], cfg; Y_nuc = Yk, x_chem = xk, lte_tab)
            if isfinite(pk) && isfinite(ek) && isfinite(csk) && csk > 0.0
                p0[k] = pk; e0[k] = ek; cs0[k] = csk; eos_ok[k] = true
            else
                p0[k] = 0.0; e0[k] = 0.0; cs0[k] = 0.0; eos_ok[k] = false
            end
        catch e
            e isa EOSConvergenceError || rethrow()
            p0[k] = 0.0; e0[k] = 0.0; cs0[k] = 0.0; eos_ok[k] = false
        end
    end

    @inbounds for j in 1:nb
        if j == 1 && (cfg.mesh.regular_centre || bc.inner_kind == :wall)
            st_p.r[1] = st_0.r[1]
        elseif j == nb && bc.outer_kind in (:wall, :inflow)
            st_p.r[nb] = st_0.r[nb]
        else
            cs_j = j == 1 ? cs0[1] : (j == nb ? cs0[nz] : max(cs0[j - 1], cs0[j]))
            dr_j = if j == 1
                st_0.r[2] - st_0.r[1]
            elseif j == nb
                st_0.r[nb] - st_0.r[nz]
            else
                min(st_0.r[j] - st_0.r[j - 1], st_0.r[j + 1] - st_0.r[j])
            end
            w_pred = 1.0
            if cs_j > 0.0 && dr_j > 0.0
                t_snd = dr_j / cs_j
                if dt_s > t_snd
                    mach = abs(st_0.u[j]) / cs_j
                    m4 = (mach * mach)^2
                    c_rat2 = (dt_s / t_snd)^2
                    w_pred = (m4 + 1.0 / c_rat2) / (m4 + 1.0)
                end
            end
            st_p.r[j] = w_pred == 1.0 ? (st_0.r[j] + st_0.u[j] * dt_s) :
                                        (st_0.r[j] + (w_pred * dt_s) * st_0.u[j])
        end
    end
    @inbounds for k in 1:nz
        if !(st_p.r[k + 1] > st_p.r[k])
            copyto!(st_p.r, st_0.r)
            return nothing
        end
    end

    # Coupled Lagrangian mass-conserving density + gas/radiation adiabatic contraction prediction
    ng = st_0.ngroups
    lrad = ng > 0 && cfg.radiation.enabled
    edges = cfg.radiation.edges_ev
    titan_pfor(nz) do k
        V0 = zone_volume(st_0.r[k], st_0.r[k + 1], sph)
        Vp = zone_volume(st_p.r[k], st_p.r[k + 1], sph)
        (V0 > 0.0 && Vp > 0.0 && Vp != V0) || return
        eta = V0 / Vp
        st_p.rho[k] = st_0.rho[k] * eta
        (eos_ok[k] && abs(eta - 1.0) > 1.0e-12 && st_0.T[k] > 0.0) || return
        T0 = st_0.T[k]
        ρ0 = st_0.rho[k]
        T1 = T0 * (1.0 + 1.0e-5)
        dT = T1 - T0
        dT > 0.0 || return
        Yk = st_0.nnuc == NNUC_NS ? view(st_0.Y_nuc, :, k) : nothing
        xk = st_0.nspecies > 0 ? view(st_0.x_chem, :, k) : nothing
        p1, e1 = try
            pk1, ek1, _ = eval_eos(ρ0, T1, cfg; Y_nuc = Yk, x_chem = xk, lte_tab)
            (pk1, ek1)
        catch e
            e isa EOSConvergenceError && return
            rethrow()
        end
        (isfinite(p1) && isfinite(e1)) || return
        dPdT_gas = max((p1 - p0[k]) / dT, 0.0)
        cV_gas   = max((e1 - e0[k]) / dT, 1.0e-30)
        w_lte = 0.0
        if lrad
            Erad_k = 0.0
            for g in 1:ng
                Erad_k += st_0.E[g, k]
            end
            Elte_k = A_RAD * (T0 * T0)^2
            if Erad_k > 0.0 && Elte_k > 0.0
                lr = log(Erad_k / Elte_k)
                w_lte = exp(-0.5 * lr * lr)
            end
        end
        aT3 = A_RAD * T0 * T0 * T0
        dPdT_tot = dPdT_gas + w_lte * (4.0 / 3.0) * aT3
        rcV_tot  = ρ0 * cV_gas + w_lte * 4.0 * aT3
        gm3m1    = clamp(T0 * dPdT_tot / max(rcV_tot, 1.0e-30), 0.0, 2.0 / 3.0)
        eta_eff  = clamp(eta, 0.2, 5.0)
        Tp       = T0 * (eta_eff ^ gm3m1)
        (isfinite(Tp) && Tp > 0.0) || return
        st_p.T[k] = Tp
        if lrad && w_lte > 1.0e-3 && Tp != T0
            b0 = Vector{Float64}(undef, ng)
            bp = Vector{Float64}(undef, ng)
            planck_group_fracs!(b0, T0, ng, edges)
            planck_group_fracs!(bp, Tp, ng, edges)
            Elte0_tot = A_RAD * (T0 * T0)^2
            Eltep_tot = A_RAD * (Tp * Tp)^2
            for g in 1:ng
                e_l0 = max(b0[g] * Elte0_tot, 1.0e-250)
                e_lp = max(bp[g] * Eltep_tot, 1.0e-250)
                st_p.E[g, k] = max(st_0.E[g, k] * ((e_lp / e_l0) ^ w_lte), 1.0e-250)
            end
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

@inline function _step_u_grid(st::SimState, cfg::TitanConfig, bc::BoundarySpec, dt::Float64,
                              u_grid_prescribed::Union{Nothing,Vector{Float64}})
    u_grid_prescribed !== nothing && return u_grid_prescribed
    cfg.mesh.mode == :adaptive || return nothing
    nz = st.nz
    ng = st.ngroups
    Etot = Vector{Float64}(undef, nz)
    @inbounds for k in 1:nz
        s = 0.0
        for g in 1:ng
            s += st.E[g, k]
        end
        Etot[k] = max(s, A_RAD * st.T[k]^4, 1.0e-30)
    end
    fix_in  = cfg.mesh.regular_centre || bc.inner_kind == :wall
    fix_out = bc.outer_kind in (:wall, :inflow)
    return adaptive_grid_velocity(st.r, st.rho, st.T, Etot, dt;
                                  spherical = is_spherical(cfg.mesh),
                                  fix_inner = fix_in, fix_outer = fix_out)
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
        ug_step = _step_u_grid(st_n, cfg, bc, dt, u_grid_prescribed)

        # An EOS non-convergence (`EOSConvergenceError`, thrown anywhere inside the stage Newton solves,
        # the BDF2 old-stage build or the error estimate) is a step rejection: it takes the SAME retry path
        # as a failed Newton solve (state rollback, `n_reject_newton`, `dt *= 0.5`). Everything else propagates.
        try
            if !use_be
                copyto!(st_g, st_n)
                old_n = build_old_stage(st_n, cfg)
                _predict_lagrangian!(st_g, st_n, cfg, bc, GAMMA * dt)
                res1 = newton_solve!(st_g, old_n, nk, cfg, bc, L, GAMMA * dt, 0.5;
                                     u_grid_prescribed = ug_step, trace_x_weight, underflow_guard)

                if res1.converged
                    copyto!(st, st_g)
                    _predict_lagrangian!(st, st_g, cfg, bc, (1.0 - GAMMA) * dt)
                    old_s = combine_bdf2_old(st_n, st_g, cfg; bc, old_n)
                    if old_s !== nothing
                        allow_csr = (res1.niters <= 10 && res1.ncauchy == 0)
                        res2 = newton_solve!(st, old_s, nk, cfg, bc, L, C2 * dt, 1.0;
                                             u_grid_prescribed = ug_step, trace_x_weight, underflow_guard,
                                             allow_cross_stage_reuse = allow_csr)
                        st2_it     = res2.niters
                        st2_cauchy = res2.ncauchy
                        if !res2.converged && allow_csr && nk.used_cross_stage_step
                            copyto!(st, st_g)
                            _predict_lagrangian!(st, st_g, cfg, bc, (1.0 - GAMMA) * dt)
                            res2_fb = newton_solve!(st, old_s, nk, cfg, bc, L, C2 * dt, 1.0;
                                                    u_grid_prescribed = ug_step, trace_x_weight, underflow_guard,
                                                    allow_cross_stage_reuse = false)
                            st2_it     = res2_fb.niters
                            st2_cauchy = res2_fb.ncauchy
                            res2 = (converged = res2_fb.converged,
                                    niters    = res2.niters + res2_fb.niters,
                                    dmax      = res2_fb.dmax,
                                    trueres   = res2_fb.trueres,
                                    ncauchy   = res2.ncauchy + res2_fb.ncauchy)
                        end

                        if res2.converged
                            err = estimate_error(st_n, st_g, st, cfg; dt = dt)
                            if err <= 1.2 || dt <= cfg.solver.dt_min * 1.01
                                evolve_composition && _post_step_diagnostics!(st, cfg)
                                st_g_out !== nothing && copyto!(st_g_out, st_g)
                                st.step += 1
                                st.time += dt
                                st.dt    = dt
                                max_st_it  = max(res1.niters, st2_it)
                                has_cauchy = (res1.ncauchy + st2_cauchy) > 0
                                under_res  = (0.0 < err < 0.15)
                                fac_max = if nrej_newton > 0
                                    0.90
                                elseif has_cauchy
                                    (max_st_it <= 8 && under_res) ? 1.05 : 0.90
                                elseif max_st_it >= 16
                                    clamp(15.0 / max_st_it, 0.85, 0.95)
                                elseif max_st_it >= 12
                                    under_res ? 1.05 : 1.0
                                elseif max_st_it >= 9
                                    under_res ? 1.20 : 1.10
                                elseif max_st_it >= 7
                                    under_res ? 1.35 : 1.20
                                else
                                    1.5
                                end
                                if st.ctrl.dt_prev > 0.0 && dt <= 1.001 * st.ctrl.dt_prev
                                    fac_max = min(fac_max, 1.2)
                                end
                                fac = if err > 0.0
                                    if nrej_newton == 0 && nrej_err == 0 && st.ctrl.err_prev > 0.0
                                        clamp(0.9 * (err ^ (-0.55)) * (st.ctrl.err_prev ^ 0.20), 0.5, fac_max)
                                    else
                                        clamp(0.9 * (err ^ (-0.5)), 0.5, fac_max)
                                    end
                                else
                                    fac_max
                                end
                                dt_phys_next = min(_lagrangian_dt_phys(st, cfg, bc),
                                                   _convective_wakeup_dt_cap(st_n, st, cfg, dt),
                                                   _thermal_cliff_dt_cap(st_n, st, cfg, dt))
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

                if nrej_newton >= 4
                    copyto!(st, st_n)
                    _predict_lagrangian!(st, st_n, cfg, bc, dt)
                    res_be = newton_solve!(st, old_n, nk, cfg, bc, L, dt, 1.0;
                                           u_grid_prescribed = ug_step, trace_x_weight, underflow_guard)
                    if res_be.converged
                        evolve_composition && _post_step_diagnostics!(st, cfg)
                        st.step += 1
                        st.time += dt
                        st.dt    = dt
                        dt_phys_next = _lagrangian_dt_phys(st, cfg, bc)
                        st.dt_next = clamp(min(dt * 0.90, dt_phys_next), cfg.solver.dt_min, cfg.solver.dt_max)
                        st.ctrl.dt_prev = dt
                        st.ctrl.be_fallback_left = 0
                        st.ctrl.n_accept += 1
                        _flush_rejects!(st, nrej_newton, nrej_err)
                        return (ok = true, dt_used = dt, mode = :be_fallback,
                                niters = res_be.niters, err_est = 0.0)
                    end
                end
            else
                copyto!(st, st_n)
                old_n = build_old_stage(st_n, cfg)
                θ = cfg.solver.integrator == :be ? cfg.solver.theta_be : 1.0
                _predict_lagrangian!(st, st_n, cfg, bc, dt)
                res_be = newton_solve!(st, old_n, nk, cfg, bc, L, dt, θ;
                                       u_grid_prescribed = ug_step, trace_x_weight, underflow_guard)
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
        dt *= (nrej_newton >= 3 ? 0.25 : 0.5)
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
