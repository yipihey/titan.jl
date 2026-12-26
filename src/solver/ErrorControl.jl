# Keep the first maximum in traversal order. isless also propagates a
# nonfinite NaN as max did, so a failed evaluation cannot pass unnoticed.
@inline function _peak(old, family, k, component, value, weight, scale, before, mid, after)
    isless(old.value, value) || return old
    (;family,k,component,value,weight,scale,before,mid,after)
end

"""Normalized TR-BDF2 curvature and its controlling term.

Indices are one based. u and w use a face and a speed scale. All
other terms use a shell and an additive offset in the logarithm.
The component is zero for scalar fields.
"""
function error_peak(st_n::SimState, st_g::SimState, st_1::SimState, cfg::TitanConfig; dt::Float64 = 0.0)
    rtol = cfg.solver.dterr_rtol
    nz   = st_n.nz
    ng   = st_n.ngroups
    ns   = st_n.nspecies
    ny   = st_n.nnuc
    has_nuc = ny == NNUC_NS
    peak = (;family=:none,k=0,component=0,value=-Inf,weight=0.,scale=0.,before=0.,mid=0.,after=0.)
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
    if cfg.mesh.mode == :eulerian && sph && nz >= 2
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
            # Extensive-mass LTE weighting for subsonic or purely infalling (`u_out < 0.35 c_s`) outer stellar /
            # radiative-precursor shells (`< 5% M_hs` inside `k_opt`) and the adjacent resolution-independent
            # (`r <= 3.5 r_opt`) neutral or continuum-thick infall-photosphere collar of stars (`M_hs >= 2 M_☉`).
            # Prevents `< 10⁻⁵ M_*` surface acoustic / He-ionization κ-mechanism / radiative-precursor breathing
            # oscillations from locking global timesteps below the 60-day precursor transit period while preserving
            # full `1.0` accuracy on outward shocks/winds/pulsations (`u_out >= 0.35 c_s`), advancing R-type/D-type
            # H II fronts, and all `Y_nuc` nuclear burning rows.
            if M_hs >= 2.0 * M_SUN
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
                    m_sub_ref = 5.0e-2 * M_hs
                    @inbounds for k in 1:k_opt
                        u_out_k = max(st_1.u[k], st_1.u[k + 1], st_g.u[k], st_g.u[k + 1])
                        u_out_k < 0.35 * max(cs_z[k], 1.0e-10) || continue
                        dm_ext = max(M_opt - st_1.m[k], 0.0)
                        dm_loc = max(st_1.m[k + 1] - st_1.m[k], 0.0)
                        if dm_ext < m_sub_ref
                            w_sub = clamp(min(dm_ext, 2.0 * dm_loc) / m_sub_ref, 0.02, 1.0)
                            w_core[k] = min(w_core[k], w_sub)
                        end
                    end
                    r_collar_max = 3.5 * st_1.r[k_opt + 1]
                    @inbounds for k in (k_opt + 1):nz
                        st_1.r[k] <= r_collar_max || break
                        u_out_k = max(st_1.u[k], st_1.u[k + 1], st_g.u[k], st_g.u[k + 1])
                        u_out_k < 0.35 * max(cs_z[k], 1.0e-10) || continue
                        col_k   = st_1.rho[k] * max(st_1.r[k + 1] - st_1.r[k], 0.0)
                        is_neutral = ns == 0 || (st_1.x_chem[1, k] < 0.05 && st_n.x_chem[1, k] < 0.05)
                        is_infall_phot = u_out_k <= 0.0 && col_k >= 1.0 &&
                                         (ns == 0 || !(st_1.x_chem[1, k] > 0.99 && st_n.x_chem[1, k] < 0.50))
                        (is_neutral || is_infall_phot) || continue
                        dm_loc = max(st_1.m[k + 1] - st_1.m[k], 0.0)
                        if dm_loc < m_sub_ref
                            w_foot = clamp(dm_loc / m_sub_ref, 0.02, 1.0)
                            w_core[k] = min(w_core[k], w_foot)
                        end
                    end
                    # Smooth mass-weighting on `< 10⁻⁷ M_hs` optically thin evacuated circumstellar vacuum gap zones
                    # outside `k_opt` so `< 10⁻⁹ M_☉` cavity wisps do not throttle main-sequence nuclear burning steps,
                    # while keeping full `1.0` weight on H II shells, accretion envelopes, and all `Y_nuc` rows.
                    @inbounds for k in (k_opt + 1):nz
                        dm_loc = max(st_1.m[k + 1] - st_1.m[k], 0.0)
                        dr_loc = max(st_1.r[k + 1] - st_1.r[k], 0.0)
                        col_k  = st_1.rho[k] * dr_loc
                        m_cav_ref = (col_k < 1.0e-2 ? 1.0e-4 : 1.0e-7) * M_hs
                        if dm_loc < m_cav_ref && col_k < 1.0e-1
                            w_cav = clamp(sqrt(dm_loc / m_cav_ref), 1.0e-4, 1.0)
                            w_core[k] = min(w_core[k], w_cav)
                        end
                    end
                end
            end
        end
    end

    k_bleach_single = 0
    k_recomb_single = 0
    if cfg.mesh.mode == :eulerian && ns >= 4
        n_bl = 0
        n_rc = 0
        @inbounds for k in 2:nz
            if st_1.x_chem[1, k - 1] > 0.99 && st_1.x_chem[1, k] > 0.999 && st_n.x_chem[1, k] < 0.999
                if st_n.x_chem[1, k] < 0.99
                    n_bl += 1
                    k_bleach_single = k
                elseif k_bleach_single == 0
                    k_bleach_single = k
                end
            end
            if st_n.x_chem[1, k] > 0.50 && st_1.x_chem[1, k] < 0.50 &&
               (k == nz || st_n.x_chem[1, k + 1] < 0.50)
                n_rc += 1
                k_recomb_single = k
            elseif k_recomb_single == 0 && st_n.x_chem[1, k] > 0.90 && st_1.x_chem[1, k] < 0.85 &&
                   (k == nz || st_n.x_chem[1, k + 1] < 0.20)
                k_recomb_single = k
            end
        end
        n_bl > 1 && (k_bleach_single = 0)
        n_rc > 1 && (k_recomb_single = 0)
    end

    @inbounds for k in 1:nz
        wc = w_core[k]
        w_ifr = if (k_bleach_single > 0 && k == k_bleach_single) || (k_recomb_single > 0 && k == k_recomb_single)
            clamp(0.8 * rtol, 0.01, 1.0)
        elseif (k_bleach_single > 0 && k == k_bleach_single + 1 && st_1.x_chem[1, k] < 0.50) ||
               (k_recomb_single > 0 && k == k_recomb_single + 1 && st_1.x_chem[1, k] < 0.50)
            clamp(5.0 * rtol, 0.05, 1.0)
        else
            1.0
        end
        e_rho = wc * fac * abs((log(st_1.rho[k]) - log(st_g.rho[k])) * inv_1g -
                               (log(st_g.rho[k]) - log(st_n.rho[k])) * inv_g) / rtol
        e_T   = wc * w_ifr * fac * abs((log(st_1.T[k])   - log(st_g.T[k]))   * inv_1g -
                                       (log(st_g.T[k])   - log(st_n.T[k]))   * inv_g) / rtol
        peak = _peak(peak,:rho,k,0,e_rho,wc,0.,st_n.rho[k],st_g.rho[k],st_1.rho[k])
        peak = _peak(peak,:T,k,0,e_T,wc*w_ifr,0.,st_n.T[k],st_g.T[k],st_1.T[k])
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
                    f_coupled = f_therm * min(1.0, ρk * drk)
                    if F_abs > 0.0
                        eta_mem = min(1.0, (drk * Etot_1) / (dt * F_abs))
                        w_rad = max(f_coupled, eta_mem)
                    else
                        w_rad = f_coupled
                    end
                end
            end
            for g in 1:ng
                l1 = log(st_1.E[g, k] + efloor)
                lg = log(st_g.E[g, k] + efloor)
                ln = log(st_n.E[g, k] + efloor)
                e_E = wc * w_ifr * w_rad * fac * abs((l1 - lg) * inv_1g - (lg - ln) * inv_g) / rtol
                peak = _peak(peak,:E,k,g,e_E,wc*w_ifr*w_rad,efloor,st_n.E[g,k],st_g.E[g,k],st_1.E[g,k])
            end
        end
        if ns > 0
            for s in 1:ns
                xflr = s <= 4 ? 5.0e-2 : 0.50
                lx1 = log(st_1.x_chem[s, k] + xflr)
                lxg = log(st_g.x_chem[s, k] + xflr)
                lxn = log(st_n.x_chem[s, k] + xflr)
                e_x = wc * w_ifr * fac * abs((lx1 - lxg) * inv_1g - (lxg - lxn) * inv_g) / rtol
                peak = _peak(peak,:x,k,s,e_x,wc*w_ifr,xflr,st_n.x_chem[s,k],st_g.x_chem[s,k],st_1.x_chem[s,k])
            end
        end
        if cfg.microphysics.include_nucnet && has_nuc
            for i in 1:ny
                ly1 = log(st_1.Y_nuc[i, k] + 1.0e-2)
                lyg = log(st_g.Y_nuc[i, k] + 1.0e-2)
                lyn = log(st_n.Y_nuc[i, k] + 1.0e-2)
                e_y = fac * abs((ly1 - lyg) * inv_1g - (lyg - lyn) * inv_g) / rtol
                peak = _peak(peak,:y,k,i,e_y,1.,1.0e-2,st_n.Y_nuc[i,k],st_g.Y_nuc[i,k],st_1.Y_nuc[i,k])
            end
        end
    end
    @inbounds for j in 2:nz
        cs_j = max(cs_z[j - 1], cs_z[j])
        usc = max(abs(st_1.u[j]), abs(st_g.u[j]), abs(st_n.u[j]), cs_j, 1e-10)
        wc_f = min(w_core[j - 1], w_core[j]) == 1.0 ? max(w_core[j - 1], w_core[j]) : 0.5 * (w_core[j - 1] + w_core[j])
        e_u = wc_f * fac * abs((st_1.u[j] - st_g.u[j]) * inv_1g -
                               (st_g.u[j] - st_n.u[j]) * inv_g) / (rtol * usc)
        peak = _peak(peak,:u,j,0,e_u,wc_f,usc,st_n.u[j],st_g.u[j],st_1.u[j])
        if cfg.convection.enabled
            wsc = max(abs(st_1.w[j]), abs(st_g.w[j]), abs(st_n.w[j]), cs_j, cfg.convection.w_floor * cs_j, 1e-10)
            e_w = wc_f * fac * abs((st_1.w[j] - st_g.w[j]) * inv_1g -
                                   (st_g.w[j] - st_n.w[j]) * inv_g) / (rtol * wsc)
            peak = _peak(peak,:w,j,0,e_w,wc_f,wsc,st_n.w[j],st_g.w[j],st_1.w[j])
        end
    end
    return peak
end

"""Maximum normalized curvature for the timestep controller."""
estimate_error(st_n,st_g,st_1,cfg;dt=0.0) = error_peak(st_n,st_g,st_1,cfg;dt).value
