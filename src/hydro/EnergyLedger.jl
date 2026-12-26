"""
Exact discrete total-energy ledger (`ETOTMON`) for Titan.jl v2.

Tracks gas internal energy (via unified `eval_eos`), nodal kinetic energy, TDC turbulent
energy (`Σ M_j w_j²`), multigroup radiation energy, exact `gravface` gravitational potential
energy, nuclear heating, thermal neutrino cooling, and boundary mechanical/radiative fluxes.
"""
module EnergyLedger

using ..Constants: G_NEWTON, A_RAD
using ..Config: TitanConfig
using ..State: SimState, density_tail
using ..MeshMotion: is_spherical, face_area, zone_volume
using ..Gravity: outer_specific_energy, ExternalHalo, halo_potential, halo_mass, gr_factor
using ..TDC: tdc_pturb
using ..NucNet: NS as NNUC_NS, eps_nuc
using ..Neutrinos: eps_nu
using ..Trbdf2: GAMMA, C2, B_BDF, _cb, combine_bdf2_old, _line_snapshot
using ..Residuals: EqLayout, build_old_stage, _tdc_par, _lte_tab_for, eval_eos, comp_moments, BoundarySpec, state_lyman_cols, av_stress, _blend_simplex_pair_θ, _blend_pos_θ

struct EnergySnapshot
    E_int::Float64
    E_kin::Float64
    E_turb::Float64
    E_rad::Float64
    E_grav::Float64
    E_tot::Float64
end

# A single accepted duration can exchange much less energy than the spacing
# of Float64 totals for the entire cloud. Keep the low part of products,
# sums and differences until the final report. Use the same two-Float64
# arithmetic as Julia's floating-point ranges, without per-shell BigFloats.
const _Wide = Base.TwicePrecision{Float64}

function _energy_components(st::SimState, cfg::TitanConfig, ext_halo)
    nz = st.nz
    ng = st.ngroups
    sph = is_spherical(cfg.mesh)
    gravity = sph && cfg.hydro.gravity != :none
    has_nuc = st.nnuc == NNUC_NS
    NcH, NcHe1, NcHe2 = state_lyman_cols(st, cfg)

    E_int = E_rad = E_kin = E_turb = E_grav = _Wide(0.0)
    previous = _Wide(0.0)
    for k in 1:nz+1
        # Half the mass of each neighbouring shell belongs to the node.
        # The missing shell at either end has zero mass.
        volume = k <= nz ? zone_volume(st.r[k], st.r[k+1], sph) : 0.0
        dm = k <= nz ? _Wide(st.rho[k],density_tail(st,k)) * volume : _Wide(0.0)
        mass = (previous + dm) * 0.5
        previous = dm
        E_kin += mass * 0.5 * st.u[k] * st.u[k]
        if cfg.convection.enabled
            E_turb += mass * st.w[k] * st.w[k]
        end
        if gravity
            if k > 1 && st.r[k] > 0
                E_grav -= mass * G_NEWTON * st.m[k] / st.r[k]
            end
            if ext_halo !== nothing
                E_grav += mass * halo_potential(ext_halo,st.r[k])
            end
        end
        k > nz && break

        Yk = has_nuc ? view(st.Y_nuc, :, k) : nothing
        xk = st.nspecies > 0 ? view(st.x_chem, :, k) : nothing
        Ek = ng > 0 ? view(st.E, :, k) : nothing
        _, ek, _ = eval_eos(st.rho[k], st.T[k], cfg; Y_nuc = Yk, x_chem = xk,
                            E_g = Ek, dr = st.r[k + 1] - st.r[k],
                            N_col_H   = NcH   === nothing ? nothing : NcH[k],
                            N_col_He1 = NcHe1 === nothing ? nothing : NcHe1[k],
                            N_col_He2 = NcHe2 === nothing ? nothing : NcHe2[k])
        E_int += dm * ek
        for g in 1:ng
            E_rad += _Wide(st.E[g,k]) * volume
        end
        for g in axes(st.E_lo,1)
            E_rad += _Wide(st.E_lo[g,k]) * volume
        end
    end
    (;E_int, E_kin, E_turb, E_rad, E_grav)
end

_total(s) = s.E_int + s.E_kin + s.E_turb + s.E_rad + s.E_grav

"""Compute discrete total energy components [erg] (or [erg cm⁻²] in planar geometry)."""
function energy_snapshot(st::SimState, cfg::TitanConfig;
                         ext_halo::Union{Nothing,ExternalHalo} = nothing)
    s = _energy_components(st,cfg,ext_halo)
    EnergySnapshot(values(s)..., _total(s))
end

# Difference the components separately so a large unchanged contribution
# (e.g. the external halo) need never be added to a small increment.
function _energy_change(old, new, cfg, ext_halo)
    a = _energy_components(old,cfg,ext_halo)
    b = _energy_components(new,cfg,ext_halo)
    change = sum(map(-,values(b),values(a)))
    Float64(change), max(abs(Float64(_total(a))),abs(Float64(_total(b))))
end

struct LedgerReport
    dE_tot::Float64
    flux_work::Float64
    src_net::Float64
    imbalance::Float64
    rel_imbalance::Float64
end

# The incoming specific energy uses prescribed species where available.
# Otherwise ResidualAssembly uses the old coupled composition. For BDF2
# this is the history of species mass divided by the history of gas mass.
function _incoming_energy(old,st,cfg,bc,initial)
    L = EqLayout(cfg)
    function history(field)
        v = view(getfield(old,field),:,old.nz)
        initial === nothing && return v
        dm(s) = s.rho[end]*zone_volume(s.r[end-1],s.r[end],is_spherical(cfg.mesh))
        mg,mn = dm(old),dm(initial)
        u = view(getfield(initial,field),:,initial.nz)
        [_cb(mg*v[i],mn*u[i])/_cb(mg,mn) for i in eachindex(v)]
    end
    x = bc.x_outer !== nothing ? bc.x_outer : L.ns > 0 ? history(:x_chem) : nothing
    Y = if bc.Y_outer !== nothing
        bc.Y_outer
    elseif st.nnuc == NNUC_NS
        L.ny == NNUC_NS ? history(:Y_nuc) : view(st.Y_nuc,:,st.nz)
    end
    eval_eos(bc.rho_outer,bc.T_outer,cfg;x_chem=x,Y_nuc=Y,lte_tab=_lte_tab_for(cfg,st))[2]
end

# Work through moving faces depends on the angular distribution at that
# stage. The coupled line refresh already evaluated the complete residual.
# For a standalone ledger, reconstruct the same stage, including the BDF
# history required by transient radiation. Never use the last Newton scratch.
function _radiation_pressure_work(before,after,cfg,bc,dt,θ,initial,stage)
    if stage !== nothing
        return stage.rad_pressure_erg_s
    end
    old = initial === nothing ? build_old_stage(before,cfg) :
          combine_bdf2_old(initial,before,cfg;bc)
    old === nothing && throw(ArgumentError("Cannot reconstruct radiation stage history"))
    sink = _line_snapshot(after,old,cfg,bc,EqLayout(cfg),dt,θ,nothing)
    sink[:rad_pressure_erg_s]
end

"""Compute single-stage boundary mechanical/radiative work and volumetric sources `(flux_work, src_net)`
matching the `θ`-centred `Residuals.residual!` discretization over duration `dt` (including the exact
`:tov_1pn` post-Newtonian gravitational work excess when `cfg.hydro.gravity == :tov_1pn`)."""
function _stage_flux_and_sources(st_old::SimState, st_new::SimState, cfg::TitanConfig,
                                 bc::BoundarySpec, dt::Float64, θ::Float64; initial=nothing,stage=nothing)
    nz  = st_new.nz
    ng  = st_new.ngroups
    sph = is_spherical(cfg.mesh)
    has_nuc = st_new.nnuc == NNUC_NS
    NcHn, NcHe1n, NcHe2n = state_lyman_cols(st_new, cfg)
    NcHo, NcHe1o, NcHe2o = state_lyman_cols(st_old, cfg)

    r1 = θ * st_new.r[1] + (1.0 - θ) * st_old.r[1]
    u1 = θ * st_new.u[1] + (1.0 - θ) * st_old.u[1]
    rb = θ * st_new.r[nz + 1] + (1.0 - θ) * st_old.r[nz + 1]
    ub = θ * st_new.u[nz + 1] + (1.0 - θ) * st_old.u[nz + 1]
    A1 = face_area(r1, sph)
    Ab = face_area(rb, sph)

    mix(a,b) = (1-θ)*a + θ*b
    # Summing p dV and the pressure force on interior faces leaves the
    # adjacent cell's pressure on each prescribed-velocity face. TDC
    # supplies the matching turbulent pressure work through gas exchange.
    function cell(st,k,cols)
        Y = has_nuc ? view(st.Y_nuc,:,k) : nothing
        x = st.nspecies > 0 ? view(st.x_chem,:,k) : nothing
        E = ng > 0 ? view(st.E,:,k) : nothing
        col(a) = a === nothing ? nothing : a[k]
        p,e,_ = eval_eos(st.rho[k],st.T[k],cfg;Y_nuc=Y,x_chem=x,E_g=E,
            dr=st.r[k+1]-st.r[k],N_col_H=col(cols[1]),N_col_He1=col(cols[2]),
            N_col_He2=col(cols[3]),lte_tab=_lte_tab_for(cfg,st))
        pt = cfg.convection.enabled ? tdc_pturb(st.w[k],st.w[k+1],st.rho[k],_tdc_par(cfg)) : 0.0
        (p,pt,e)
    end
    function face_state(k)
        pn,tn,en = cell(st_new,k,(NcHn,NcHe1n,NcHe2n))
        po,to,eo = cell(st_old,k,(NcHo,NcHe1o,NcHe2o))
        mix(po,pn)+mix(to,tn),mix(eo,en)
    end
    p1 = iszero(u1) ? 0.0 : first(face_state(1))

    # TITAN tensor viscous stress of zone k (θ-stage values, the same `av_stress` as the residual). Boundary work A u qf:
    # node 1 (no momentum row) and an outer wall/inflow node; free/constant_p outer nodes carry the force in the momentum row.
    function zone_qf(k::Int)
        rk = θ * st_new.r[k]     + (1.0 - θ) * st_old.r[k]
        rp = θ * st_new.r[k + 1] + (1.0 - θ) * st_old.r[k + 1]
        uk = θ * st_new.u[k]     + (1.0 - θ) * st_old.u[k]
        up = θ * st_new.u[k + 1] + (1.0 - θ) * st_old.u[k + 1]
        dk = θ * st_new.rho[k]   + (1.0 - θ) * st_old.rho[k]
        Tk = θ * st_new.T[k]     + (1.0 - θ) * st_old.T[k]
        Yk = has_nuc ? [θ * st_new.Y_nuc[i, k] + (1.0 - θ) * st_old.Y_nuc[i, k] for i in 1:NNUC_NS] : nothing
        # sound speed at the θ-stage state with the SAME arguments as the residual's csθ (θ-weighted x, E_g, dr, N_col)
        mixv(a, b) = θ .* a .+ (1.0 - θ) .* b
        xk = if st_new.nspecies <= 0
            nothing
        elseif cfg.radiation.closure !== :m1 || θ == 1.0 || st_new.nspecies < 2
            mixv(st_new.x_chem[:, k], st_old.x_chem[:, k])
        else
            ns_k = st_new.nspecies
            xv = mixv(st_new.x_chem[:, k], st_old.x_chem[:, k])
            xv[1], xv[2] = _blend_simplex_pair_θ(st_new.x_chem[1, k], st_new.x_chem[2, k], st_old.x_chem[1, k], st_old.x_chem[2, k], θ)
            if ns_k >= 4
                xv[3], xv[4] = _blend_simplex_pair_θ(st_new.x_chem[3, k], st_new.x_chem[4, k], st_old.x_chem[3, k], st_old.x_chem[4, k], θ)
            end
            if cfg.microphysics.include_deuterium && ns_k >= 6
                xv[5], xv[6] = _blend_simplex_pair_θ(st_new.x_chem[5, k], st_new.x_chem[6, k], st_old.x_chem[5, k], st_old.x_chem[6, k], θ)
            end
            xv
        end
        Ek = if ng <= 0
            nothing
        elseif cfg.radiation.closure === :m1 && θ != 1.0
            [_blend_pos_θ(st_new.E[g, k], st_old.E[g, k], θ) for g in 1:ng]
        else
            mixv(st_new.E[:, k], st_old.E[:, k])
        end
        nc(a, b) = a === nothing ? nothing : θ * a[k] + (1.0 - θ) * b[k]
        _, _, csk = eval_eos(dk, Tk, cfg; Y_nuc = Yk, x_chem = xk, E_g = Ek, dr = rp - rk,
                             N_col_H = nc(NcHn, NcHo), N_col_He1 = nc(NcHe1n, NcHe1o), N_col_He2 = nc(NcHe2n, NcHe2o))
        uork = sph ? ((cfg.mesh.regular_centre && k == 1) ? up / rp : uk / rk) : 0.0
        cfg.hydro.hydrostatic && return 0.0              # hydrostatic rows carry no AV stress (Residuals)
        return av_stress(cfg.hydro, rk, rp, uk, up, uork, dk, csk, face_area(rk, sph), face_area(rp, sph),
                         zone_volume(rk, rp, sph), sph)[1]
    end
    q1 = zone_qf(1)
    qb = bc.outer_kind in (:free, :constant_p) ? 0.0 : zone_qf(nz)

    P_out = Ab * qb * ub
    P_in_mech = A1 * (p1 + q1) * u1
    if bc.outer_kind in (:free, :constant_p)
        P_out += Ab * bc.p_outer * ub
    elseif bc.outer_kind == :inflow
        p_face,e_zone = face_state(nz)
        vrel = ub - (st_new.r[end]-st_old.r[end])/dt
        rho_up = vrel < 0 ? bc.rho_outer : mix(st_old.rho[nz],st_new.rho[nz])
        e_up = vrel < 0 ? _incoming_energy(st_old,st_new,cfg,bc,initial) : e_zone
        P_out += Ab * (ub*p_face + vrel*rho_up*(e_up + 0.5*ub^2))
    end

    if cfg.hydro.compatible_gravity_work && bc.outer_kind == :inflow
        outer_dm(s) = s.rho[end]*zone_volume(s.r[end-1],s.r[end],true)
        specific = outer_specific_energy(mix(st_old.r[nz],st_new.r[nz]),rb,
            mix(st_old.m[nz],st_new.m[nz]),mix(st_old.m[end],st_new.m[end]),
            mix(outer_dm(st_old),outer_dm(st_new)),bc.ext_halo)
        P_out += Ab*vrel*rho_up*specific
    end

    P_rad = 0.0
    if cfg.radiation.enabled && ng > 0
        Erb = 0.0
        for g in 1:ng
            F1 = θ * st_new.F[g, 1]      + (1.0 - θ) * st_old.F[g, 1]
            Fb = θ * st_new.F[g, nz + 1] + (1.0 - θ) * st_old.F[g, nz + 1]
            P_rad += Ab * Fb - A1 * F1
            Erb += cfg.radiation.closure === :m1 ? _blend_pos_θ(st_new.E[g, nz], st_old.E[g, nz], θ) :
                                                   (θ * st_new.E[g, nz] + (1.0 - θ) * st_old.E[g, nz])
        end
        # Sum the upwind E_adv_f[nb] in ResidualAssembly across groups.
        # The Planck fractions partition a*T^4. Use the outer zone on reversal.
        # The inflow boundary is fixed, and transport uses grid-relative velocity.
        if bc.outer_kind == :inflow
            vrel = ub - (st_new.r[end] - st_old.r[end]) / dt
            Tbg = bc.T_rad_outer >= 0.0 ? bc.T_rad_outer : cfg.radiation.t_cmb
            E_upwind = vrel < 0 ? A_RAD * max(Tbg, 0.0)^4 : Erb
            P_rad += Ab * vrel * E_upwind
        end
        if !iszero(Ab*ub) || !iszero(A1*u1)
            P_rad += _radiation_pressure_work(st_old,st_new,cfg,bc,dt,θ,initial,stage)
        end
    end

    # Integrated volumetric nuclear heating minus neutrino cooling
    src_net = 0.0
    if (cfg.microphysics.include_nucnet && has_nuc) || cfg.microphysics.include_neutrinos
        Yθk = has_nuc ? Vector{Float64}(undef, NNUC_NS) : Float64[]
        for k in 1:nz
            dVn = zone_volume(st_new.r[k], st_new.r[k + 1], sph)
            dVo = zone_volume(st_old.r[k], st_old.r[k + 1], sph)
            dmθ = θ * (st_new.rho[k] * dVn) + (1.0 - θ) * (st_old.rho[k] * dVo)
            dθk = θ * st_new.rho[k] + (1.0 - θ) * st_old.rho[k]
            Tθk = θ * st_new.T[k]   + (1.0 - θ) * st_old.T[k]
            if has_nuc
                @inbounds for i in 1:NNUC_NS
                    Yθk[i] = θ * st_new.Y_nuc[i, k] + (1.0 - θ) * st_old.Y_nuc[i, k]
                end
            end
            Yk = has_nuc ? Yθk : nothing
            if cfg.microphysics.include_nucnet && has_nuc
                src_net += dt * eps_nuc(dθk, Tθk, Yk) * dmθ
            end
            if cfg.microphysics.include_neutrinos
                Ye_k, z2y_k, _, _ = comp_moments(cfg, Yk)
                src_net -= dt * eps_nu(dθk, Tθk, Ye_k, z2y_k) * dmθ
            end
        end
    end

    # Exact post-Newtonian gravitational work excess when gravity == :tov_1pn:
    # Residuals applies g_tov = g_N * f_gr, while Newtonian E_grav tracks -G m M / r,
    # so the non-Newtonian 1PN force does discrete work -dt * ∑ M_j uθ_j * g_N * (f_gr - 1).
    if sph && cfg.hydro.gravity == :tov_1pn
        par = _tdc_par(cfg)
        dVn = [zone_volume(st_new.r[k], st_new.r[k + 1], true) for k in 1:nz]
        dVo = [zone_volume(st_old.r[k], st_old.r[k + 1], true) for k in 1:nz]
        dmθ = [θ * st_new.rho[k] * dVn[k] + (1.0 - θ) * st_old.rho[k] * dVo[k] for k in 1:nz]
        dθ  = [θ * st_new.rho[k] + (1.0 - θ) * st_old.rho[k] for k in 1:nz]
        pθ  = Vector{Float64}(undef, nz)
        eθ  = Vector{Float64}(undef, nz)
        Ptθ = zeros(Float64, nz)
        Erθ = zeros(Float64, nz)
        for k in 1:nz
            Yn = has_nuc ? view(st_new.Y_nuc, :, k) : nothing
            Yo = has_nuc ? view(st_old.Y_nuc, :, k) : nothing
            xn = st_new.nspecies > 0 ? view(st_new.x_chem, :, k) : nothing
            xo = st_old.nspecies > 0 ? view(st_old.x_chem, :, k) : nothing
            En = ng > 0 ? view(st_new.E, :, k) : nothing
            Eo = ng > 0 ? view(st_old.E, :, k) : nothing
            pn, en, _ = eval_eos(st_new.rho[k], st_new.T[k], cfg; Y_nuc = Yn, x_chem = xn,
                                 E_g = En, dr = st_new.r[k + 1] - st_new.r[k],
                                 N_col_H   = NcHn   === nothing ? nothing : NcHn[k],
                                 N_col_He1 = NcHe1n === nothing ? nothing : NcHe1n[k],
                                 N_col_He2 = NcHe2n === nothing ? nothing : NcHe2n[k])
            po, eo, _ = eval_eos(st_old.rho[k], st_old.T[k], cfg; Y_nuc = Yo, x_chem = xo,
                                 E_g = Eo, dr = st_old.r[k + 1] - st_old.r[k],
                                 N_col_H   = NcHo   === nothing ? nothing : NcHo[k],
                                 N_col_He1 = NcHe1o === nothing ? nothing : NcHe1o[k],
                                 N_col_He2 = NcHe2o === nothing ? nothing : NcHe2o[k])
            pθ[k] = θ * pn + (1.0 - θ) * po
            eθ[k] = θ * en + (1.0 - θ) * eo
            if cfg.convection.enabled
                Ptn = tdc_pturb(st_new.w[k], st_new.w[k + 1], st_new.rho[k], par)
                Pto = tdc_pturb(st_old.w[k], st_old.w[k + 1], st_old.rho[k], par)
                Ptθ[k] = θ * Ptn + (1.0 - θ) * Pto
            end
            for g in 1:ng
                Erθ[k] += cfg.radiation.closure === :m1 ? _blend_pos_θ(st_new.E[g, k], st_old.E[g, k], θ) :
                                                          (θ * st_new.E[g, k] + (1.0 - θ) * st_old.E[g, k])
            end
        end
        for j in 2:(nz + 1)
            rj = θ * st_new.r[j] + (1.0 - θ) * st_old.r[j]
            rj > 0.0 || continue
            uj = θ * st_new.u[j] + (1.0 - θ) * st_old.u[j]
            mj = θ * st_new.m[j] + (1.0 - θ) * st_old.m[j]
            m_tot_j = bc.ext_halo === nothing ? mj : (mj + halo_mass(bc.ext_halo, rj))
            Mj = j <= nz ? 0.5 * (dmθ[j - 1] + dmθ[j]) : 0.5 * dmθ[nz]
            if j <= nz
                rho_f = 0.5 * (dθ[j - 1] + dθ[j])
                P_f   = 0.5 * (pθ[j - 1] + pθ[j] + Ptθ[j - 1] + Ptθ[j]) + (Erθ[j - 1] + Erθ[j]) / 6.0
                e_f   = 0.5 * (eθ[j - 1] + eθ[j]) + 0.5 * (Erθ[j - 1] / dθ[j - 1] + Erθ[j] / dθ[j])
            else
                rho_f = dθ[nz]
                P_f   = pθ[nz] + Ptθ[nz]
                e_f   = eθ[nz]
            end
            fgr = gr_factor(rj, m_tot_j, rho_f, P_f, e_f)
            gN  = G_NEWTON * m_tot_j / (rj * rj)
            src_net -= dt * Mj * uj * gN * (fgr - 1.0)
        end
    end

    flux_work = dt * (P_out - P_in_mech + P_rad)
    return (flux_work = flux_work, src_net = src_net)
end

# The line field carries energy separately from the multigroup fluxes.
# A coupled state alone cannot recover the time-integrated boundary work.
function _line_work(st,cfg,h2;trbdf2=false)
    if cfg.microphysics.include_h2_ali && st.nh2lev > 0
        h2 !== nothing && isfinite(h2.escaped_erg) ||
            throw(ArgumentError("Supply the H₂ boundary budget from the accepted step"))
        (h2.midpoint !== nothing)==trbdf2 ||
            throw(ArgumentError("Line budget belongs to a different integrator"))
        isfinite(h2.endpoint.rad_pressure_erg_s) &&
            (!trbdf2 || isfinite(h2.midpoint.rad_pressure_erg_s)) ||
            throw(ArgumentError("Nonfinite radiation pressure work"))
        return h2.escaped_erg
    end
    h2 === nothing || throw(ArgumentError("Unexpected H₂ boundary budget"))
    0.0
end

"""
Check total energy conservation over a single step of duration `dt` from `st_old` to `st_new`.
`θ` is the time-centring used in the step (`0.5` for TR, `1.0` for BE).
"""
function check_step_energy(st_old::SimState, st_new::SimState, cfg::TitanConfig,
                           bc::BoundarySpec, dt::Float64, θ::Float64; h2=nothing)
    dE, stored = _energy_change(st_old,st_new,cfg,bc.ext_halo)
    lines = _line_work(st_new,cfg,h2)
    fs = _stage_flux_and_sources(st_old, st_new, cfg, bc, dt, θ;
                                 stage=h2 === nothing ? nothing : h2.endpoint)
    flux_work = fs.flux_work + lines
    imb = dE + flux_work - fs.src_net
    scale = max(stored, abs(flux_work), abs(fs.src_net), 1e-30)
    return LedgerReport(dE, flux_work, fs.src_net, imb, abs(imb) / scale)
end

"""
Check TR-BDF2 energy conservation with the same Bank et al. (1985)
coefficients as the solver. Combining the two residual equations gives

  Stage 1: `E_γ - E_n + γ dt (W_1 - S_1) = 0`
  Stage 2: `E_1 - [E_γ + B (E_γ - E_n)] + c₂ dt (W_2 - S_2) = 0`
  ⇒ `E_1 - E_n + [(1 + B) γ dt W_1 + c₂ dt W_2] - [(1 + B) γ dt S_1 + c₂ dt S_2] ≡ 0`!
Notice `(1 + B) γ + c₂ = (1/(2 - γ)) + (1 - γ)/(2 - γ) === 1` identically!
"""
function check_trbdf2_energy(st_n::SimState, st_g::SimState, st_1::SimState,
                             cfg::TitanConfig, bc::BoundarySpec, dt::Float64; h2=nothing)
    γ,B,c2 = GAMMA,B_BDF,C2
    dE, stored = _energy_change(st_n,st_1,cfg,bc.ext_halo)
    lines = _line_work(st_1,cfg,h2;trbdf2=true)
    fs1 = _stage_flux_and_sources(st_n, st_g, cfg, bc, γ * dt, 0.5;
                                  stage=h2 === nothing ? nothing : h2.midpoint)
    fs2 = _stage_flux_and_sources(st_g, st_1, cfg, bc, c2 * dt, 1.0; initial=st_n,
                                  stage=h2 === nothing ? nothing : h2.endpoint)
    w1  = 1.0 + B
    flux_work = w1 * fs1.flux_work + fs2.flux_work + lines
    src_net   = w1 * fs1.src_net   + fs2.src_net
    imb = dE + flux_work - src_net
    scale = max(stored, abs(flux_work), abs(src_net), 1e-30)
    return LedgerReport(dE, flux_work, src_net, imb, abs(imb) / scale)
end

export EnergySnapshot, energy_snapshot, LedgerReport, check_step_energy, check_trbdf2_energy

end # module EnergyLedger
