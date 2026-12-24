# Rearrange (m*q)* / m* around the TR stage so constant fractions are
# exact even when the two stage masses differ. Keep legacy arithmetic
# for runs without compensated mass storage.
@inline function _fraction_history(qg, qn, mg, mn, ms, compensated)
    compensated || return _cb(mg*qg, mn*qn) / ms
    qg + B_BDF * (mn * (qg - qn)) / ms
end

"""
Build the combined BDF2 "old" state `y* = y_γ + B (y_γ - y_n)` on conserved quantities
(mass, gas internal energy, radiation energy, momentum, coupled chemical species `x_chem`,
coupled nuclear species `Y_nuc`, TDC turbulent velocity) plus the exact `kstar`
energy compatibility term for motion, turbulence and fixed-grid self-gravity.

The stage-2 solve uses θ = 1, so `Residuals.residual!` reads the old stage ONLY through
the products it differences in time, each of which is LINEAR in a conserved quantity:
`dm`, `dm·e`, `dm·x`, `dm·Y`, `dV·E`, `M·u`, `M·w` (TDC row), `M·F/ρ_f` (radiation momentum),
`r`, `m`, plus the quadratic energy-bookkeeping terms `M·u²`, `M·w²` that `kstar` makes exact.
`y*` is the exact BDF2 history `cb(y_γ, y_n)` of each such product. It is a linear
extrapolation and need not be a physical state (`w*<0`, `x*∉(0,1)`, `T*<0` are all legal),
so NO positivity test is applied to it. The θ-blended fields `ρ, T, E, p, P_turb, w, u, r`
enter the residual as `θ·new + (1−θ)·old` and the `(1−θ)=0` term drops out at θ = 1.
The transient IR group on a fixed mesh differences the two-part density
before multiplying by volume. Its pseudo-state E and remainder carry
the conserved history directly.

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
    gas = Vector{GasStorage}(undef, nz)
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
        # Extrapolate both conserved products before dividing by the
        # pseudo-mass. Keep the original primitive history for other rows.
        gas_n = old_n === nothing ? GasStorage(st_n.rho[k],dV_n[k],en_k,density_tail(st_n,k)) : old_n.gas[k]
        gas[k] = _cb(GasStorage(st_g.rho[k],dV_g[k],eg_k,density_tail(st_g,k)),gas_n)
        me_s   = _cb(dm_g[k] * eg_k, dm_n[k] * en_k)
        e_s[k] = me_s / dm_s[k]
        p_s[k] = _cb(pg_k, pn_k)
        T_s[k] = _cb(st_g.T[k], st_n.T[k])   # unused at θ = 1 (weight 1−θ = 0); no sign requirement
    end

    inflow_out = bc !== nothing && bc.outer_kind == :inflow
    x_s = Matrix{Float64}(undef, ns, nz)
    for k in 1:nz
        for s in 1:ns
            x_s[s, k] = _fraction_history(st_g.x_chem[s,k], st_n.x_chem[s,k],
                dm_g[k], dm_n[k], dm_s[k], cfg.hydro.compensated_density)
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
        Y_s[i, k] = _fraction_history(st_g.Y_nuc[i,k], st_n.Y_nuc[i,k],
            dm_g[k], dm_n[k], dm_s[k], cfg.hydro.compensated_density)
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
    if cfg.hydro.compatible_gravity_work
        # Q(y*) - [(1+B)Q(yγ) - B Q(yn)] = B(1+B)Q(yγ-yn).
        # Difference densities first to avoid subtracting binding energies
        # of nearly identical shells. Radii are fixed in this mode.
        for k in 1:nz
            dm = (st_g.rho[k]-st_n.rho[k])*dV_n[k]
            q = binding_quadratic(k,st_n.r,st_g.m,st_n.m,dm)
            kstar[k] = B_BDF*(1+B_BDF)*q
        end
    end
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
    # BDF2 history of M·w. If w_n > 0 and w_γ = 0, the history is negative.
    # Only the physical endpoints are constrained to nonnegative speeds.
    w_s = zeros(Float64, nz + 1)
    P_turb_s = zeros(Float64, nz)
    if cfg.convection.enabled
        par = _tdc_par(cfg)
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

    ir = if cfg.radiation.transient_ir
        st_n.r == st_g.r || throw(ArgumentError("Transient IR grid moved"))
        # V is identical at all stages. Extrapolate density directly
        # so the bath does not round away the BDF history increment.
        tail = similar(st_n.E_lo)
        for k in 1:nz, g in axes(tail,1)
            E_s[g,k],tail[g,k] = TimeRays.extrapolate(st_n.E[g,k],st_n.E_lo[g,k],
                                                      st_g.E[g,k],st_g.E_lo[g,k],B_BDF)
            E_vol_s[g,k] = E_s[g,k]*dV_s[k]
        end
        history = TimeRays.extrapolate!(similar(st_n.ir_history),st_n.ir_history,st_g.ir_history,B_BDF)
        TimeRays.Stage(TimeRays.geometry(st_n.r,cfg.radiation.ir_rings),history,false,tail)
    end
    return OldStageData(r_s, m_s, u_s, w_s, dV_s, dm_s, e_s, p_s, P_turb_s, E_vol_s, F_s,
                        rho_s, T_s, E_s, x_s, Y_s, kstar, gas, ir, nothing)
end
