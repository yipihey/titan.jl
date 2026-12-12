"""
Exact discrete total-energy ledger (`ETOTMON`) for Titan.jl v2.

Tracks gas internal energy (via unified `eval_eos`), nodal kinetic energy, TDC turbulent
energy (`Σ M_j w_j²`), multigroup radiation energy, exact `gravface` gravitational potential
energy, nuclear heating, thermal neutrino cooling, and boundary mechanical/radiative fluxes.
"""
module EnergyLedger

using ..Constants: G_NEWTON, A_RAD
using ..Config: TitanConfig
using ..State: SimState
using ..MeshMotion: is_spherical, face_area, zone_volume
using ..Gravity: outer_specific_energy, ExternalHalo, halo_potential, halo_mass, gr_factor
using ..TDC: TDCPar, tdc_pturb
using ..NucNet: NS as NNUC_NS, eps_nuc
using ..Neutrinos: eps_nu
using ..Residuals: eval_eos, comp_moments, BoundarySpec, state_lyman_cols, av_stress

struct EnergySnapshot
    E_int::Float64
    E_kin::Float64
    E_turb::Float64
    E_rad::Float64
    E_grav::Float64
    E_tot::Float64
end

"""Compute discrete total energy components [erg] (or [erg cm⁻²] in planar geometry)."""
function energy_snapshot(st::SimState, cfg::TitanConfig;
                         ext_halo::Union{Nothing,ExternalHalo} = nothing)
    nz  = st.nz
    ng  = st.ngroups
    sph = is_spherical(cfg.mesh)
    dV  = [zone_volume(st.r[k], st.r[k + 1], sph) for k in 1:nz]
    dm  = [st.rho[k] * dV[k] for k in 1:nz]
    has_nuc = st.nnuc == NNUC_NS
    NcH, NcHe1, NcHe2 = state_lyman_cols(st, cfg)

    E_int = 0.0
    E_rad = 0.0
    for k in 1:nz
        Yk = has_nuc ? view(st.Y_nuc, :, k) : nothing
        xk = st.nspecies > 0 ? view(st.x_chem, :, k) : nothing
        Ek = ng > 0 ? view(st.E, :, k) : nothing
        _, ek, _ = eval_eos(st.rho[k], st.T[k], cfg; Y_nuc = Yk, x_chem = xk,
                            E_g = Ek, dr = st.r[k + 1] - st.r[k],
                            N_col_H   = NcH   === nothing ? nothing : NcH[k],
                            N_col_He1 = NcHe1 === nothing ? nothing : NcHe1[k],
                            N_col_He2 = NcHe2 === nothing ? nothing : NcHe2[k])
        E_int += dm[k] * ek
        for g in 1:ng
            E_rad += st.E[g, k] * dV[k]
        end
    end

    # Nodal kinetic energy matching momentum control volumes M_j = 0.5*(dm_{j-1} + dm_j)
    E_kin  = 0.0
    E_turb = 0.0
    for j in 2:nz
        Mj = 0.5 * (dm[j - 1] + dm[j])
        E_kin += 0.5 * Mj * st.u[j]^2
        if cfg.convection.enabled
            E_turb += Mj * st.w[j]^2
        end
    end
    E_kin += 0.25 * dm[1] * st.u[1]^2 + 0.25 * dm[nz] * st.u[nz + 1]^2
    if cfg.convection.enabled
        E_turb += 0.5 * dm[1] * st.w[1]^2 + 0.5 * dm[nz] * st.w[nz + 1]^2
    end

    # Exact node-mass gravitational binding energy: -∑_j G m_j M_j / r_j (+ static DM halo potential)
    E_grav = 0.0
    if sph && cfg.hydro.gravity != :none
        for j in 2:nz
            Mj = 0.5 * (dm[j - 1] + dm[j])
            st.r[j] > 0.0 && (E_grav -= G_NEWTON * st.m[j] * Mj / st.r[j])
            ext_halo !== nothing && (E_grav += Mj * halo_potential(ext_halo, st.r[j]))
        end
        if st.r[nz + 1] > 0.0
            E_grav -= G_NEWTON * st.m[nz + 1] * (0.5 * dm[nz]) / st.r[nz + 1]
        end
        if ext_halo !== nothing
            E_grav += (0.5 * dm[1])  * halo_potential(ext_halo, st.r[1]) +
                      (0.5 * dm[nz]) * halo_potential(ext_halo, st.r[nz + 1])
        end
    end

    return EnergySnapshot(E_int, E_kin, E_turb, E_rad, E_grav, E_int + E_kin + E_turb + E_rad + E_grav)
end

struct LedgerReport
    dE_tot::Float64
    flux_work::Float64
    src_net::Float64
    imbalance::Float64
    rel_imbalance::Float64
end

"""Compute single-stage boundary mechanical/radiative work and volumetric sources `(flux_work, src_net)`
matching the `θ`-centred `Residuals.residual!` discretization over duration `dt` (including the exact
`:tov_1pn` post-Newtonian gravitational work excess when `cfg.hydro.gravity == :tov_1pn`)."""
function _stage_flux_and_sources(st_old::SimState, st_new::SimState, cfg::TitanConfig,
                                 bc::BoundarySpec, dt::Float64, θ::Float64)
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

    Y1n = has_nuc ? view(st_new.Y_nuc, :, 1) : nothing
    Y1o = has_nuc ? view(st_old.Y_nuc, :, 1) : nothing
    x1n = st_new.nspecies > 0 ? view(st_new.x_chem, :, 1) : nothing
    x1o = st_old.nspecies > 0 ? view(st_old.x_chem, :, 1) : nothing
    E1n = ng > 0 ? view(st_new.E, :, 1) : nothing
    E1o = ng > 0 ? view(st_old.E, :, 1) : nothing
    p1n, _, _ = eval_eos(st_new.rho[1], st_new.T[1], cfg; Y_nuc = Y1n, x_chem = x1n,
                         E_g = E1n, dr = st_new.r[2] - st_new.r[1],
                         N_col_H   = NcHn   === nothing ? nothing : NcHn[1],
                         N_col_He1 = NcHe1n === nothing ? nothing : NcHe1n[1],
                         N_col_He2 = NcHe2n === nothing ? nothing : NcHe2n[1])
    p1o, _, _ = eval_eos(st_old.rho[1], st_old.T[1], cfg; Y_nuc = Y1o, x_chem = x1o,
                         E_g = E1o, dr = st_old.r[2] - st_old.r[1],
                         N_col_H   = NcHo   === nothing ? nothing : NcHo[1],
                         N_col_He1 = NcHe1o === nothing ? nothing : NcHe1o[1],
                         N_col_He2 = NcHe2o === nothing ? nothing : NcHe2o[1])
    p1 = θ * p1n + (1.0 - θ) * p1o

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
        xk = st_new.nspecies > 0 ? mixv(st_new.x_chem[:, k], st_old.x_chem[:, k]) : nothing
        Ek = ng > 0 ? mixv(st_new.E[:, k], st_old.E[:, k]) : nothing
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
    elseif bc.outer_kind == :inflow && ub < 0.0
        Yz = has_nuc ? view(st_new.Y_nuc, :, nz) : nothing
        xz = st_old.nspecies > 0 ? view(st_old.x_chem, :, nz) : nothing
        p_in, e_in, _ = eval_eos(bc.rho_outer, bc.T_outer, cfg; Y_nuc = Yz, x_chem = xz)
        P_out += Ab * ub * (bc.rho_outer * (e_in + 0.5 * ub^2) + p_in)
    end

    if cfg.hydro.compatible_gravity_work && bc.outer_kind == :inflow
        mix(a,b) = (1-θ)*a + θ*b
        outer_dm(s) = s.rho[end]*zone_volume(s.r[end-1],s.r[end],true)
        specific = outer_specific_energy(mix(st_old.r[nz],st_new.r[nz]),rb,
            mix(st_old.m[nz],st_new.m[nz]),mix(st_old.m[end],st_new.m[end]),
            mix(outer_dm(st_old),outer_dm(st_new)),bc.ext_halo)
        vrel = ub - (st_new.r[end]-st_old.r[end])/dt
        rho_up = vrel < 0 ? bc.rho_outer : mix(st_old.rho[nz],st_new.rho[nz])
        P_out += Ab*vrel*rho_up*specific
    end

    P_rad = 0.0
    if cfg.radiation.enabled && ng > 0
        Er1 = 0.0; Erb = 0.0
        for g in 1:ng
            F1 = θ * st_new.F[g, 1]      + (1.0 - θ) * st_old.F[g, 1]
            Fb = θ * st_new.F[g, nz + 1] + (1.0 - θ) * st_old.F[g, nz + 1]
            P_rad += Ab * Fb - A1 * F1
            Er1 += θ * st_new.E[g, 1]  + (1.0 - θ) * st_old.E[g, 1]
            Erb += θ * st_new.E[g, nz] + (1.0 - θ) * st_old.E[g, nz]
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
        # Moving-boundary radiation pressure work matching Residuals.jl wk = A_{k+1} u_{k+1} f E - A_k u_k f E
        P_rad += Ab * ub * (Erb / 3.0) - A1 * u1 * (Er1 / 3.0)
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
        par = TDCPar(α_p = 2.0 / 3.0, α_t = cfg.convection.alpha_t, α_D = cfg.convection.alpha_d)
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
                Erθ[k] += θ * st_new.E[g, k] + (1.0 - θ) * st_old.E[g, k]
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
function _line_work(st,cfg,h2)
    if cfg.microphysics.include_h2_ali && st.nh2lev > 0
        h2 !== nothing && isfinite(h2.escaped_erg) ||
            throw(ArgumentError("Supply the H₂ boundary budget from the accepted step"))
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
    s0 = energy_snapshot(st_old, cfg; ext_halo = bc.ext_halo)
    s1 = energy_snapshot(st_new, cfg; ext_halo = bc.ext_halo)
    dE = s1.E_tot - s0.E_tot
    fs = _stage_flux_and_sources(st_old, st_new, cfg, bc, dt, θ)
    flux_work = fs.flux_work + _line_work(st_new,cfg,h2)
    imb = dE + flux_work - fs.src_net
    scale = max(abs(s0.E_tot), abs(s1.E_tot), abs(flux_work), abs(fs.src_net), 1e-30)
    return LedgerReport(dE, flux_work, fs.src_net, imb, abs(imb) / scale)
end

"""
Check exact full 2-stage TR-BDF2 total energy conservation over a step `(st_n → st_g → st_1)`
of duration `dt` using Bank et al. (1985) weights (`γ = 2 - √2`, `a = 1/(γ(2-γ))`,
`b = (1-γ)²/(γ(2-γ))`, `c₂ = (1-γ)/(2-γ)`).

Combines Stage 1 (`st_n → st_g`, `γ dt`, `θ = 0.5`) and Stage 2 (`y* → st_1`, `c₂ dt`, `θ = 1.0`)
with the exact algebraic identity `E(t_{n+1}) - E(t_n) = c₂ ΔE_stage2/c₂ + (1 - c₂/...)`,
i.e. `ΔE = (γ/2) F(t_n) + (γ/2) F(t_γ) ...` with exact quadrature weights
`w_n = γ/2 * (1 - γ)/(2 - γ) * ...` simplified directly from the two discrete residual equations:
  Stage 1: `E_γ - E_n + γ dt (W_1 - S_1) = 0`
  Stage 2: `E_1 - [E_γ + B (E_γ - E_n)] + c₂ dt (W_2 - S_2) = 0`
  ⇒ `E_1 - E_n + [(1 + B) γ dt W_1 + c₂ dt W_2] - [(1 + B) γ dt S_1 + c₂ dt S_2] ≡ 0`!
Notice `(1 + B) γ + c₂ = (1/(2 - γ)) + (1 - γ)/(2 - γ) === 1` identically!
"""
function check_trbdf2_energy(st_n::SimState, st_g::SimState, st_1::SimState,
                             cfg::TitanConfig, bc::BoundarySpec, dt::Float64; h2=nothing)
    γ  = 2.0 - sqrt(2.0)
    B  = (1.0 - γ)^2 / (γ * (2.0 - γ))
    c2 = (1.0 - γ) / (2.0 - γ)
    s0 = energy_snapshot(st_n, cfg; ext_halo = bc.ext_halo)
    s1 = energy_snapshot(st_1, cfg; ext_halo = bc.ext_halo)
    dE = s1.E_tot - s0.E_tot
    fs1 = _stage_flux_and_sources(st_n, st_g, cfg, bc, γ * dt, 0.5)
    fs2 = _stage_flux_and_sources(st_g, st_1, cfg, bc, c2 * dt, 1.0)
    w1  = 1.0 + B
    flux_work = w1 * fs1.flux_work + fs2.flux_work + _line_work(st_1,cfg,h2)
    src_net   = w1 * fs1.src_net   + fs2.src_net
    imb = dE + flux_work - src_net
    scale = max(abs(s0.E_tot), abs(s1.E_tot), abs(flux_work), abs(src_net), 1e-30)
    return LedgerReport(dE, flux_work, src_net, imb, abs(imb) / scale)
end

export EnergySnapshot, energy_snapshot, LedgerReport, check_step_energy, check_trbdf2_energy

end # module EnergyLedger
