# Shared by the 100-zone stellar benchmarks and convection diagnostics.
using Titan
using Titan.Constants: G_NEWTON, M_SUN, R_SUN, A_RAD, DEFAULT_MG6_EDGES_EV
using Titan.LteCache: get_lte_table
using Titan.Residuals: eval_eos
using Titan.MeshMotion: zone_volume
using Titan.MultigroupRad: planck_group_fracs!
using Titan.NucNet: NucNet, primordial_composition

# Self-contained Lane-Emden polytrope builder for 100-zone stellar benchmarks
function _polytrope_100z(nz::Int, M_tot::Float64, R_star::Float64, n_poly::Float64,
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

"""The 15-solar-mass perturbed polytrope in benchmark 8.4, initially at rest."""
function stellar_onset()
    cfg_zams = TitanConfig(
        mesh = MeshConfig(geometry = :spherical, mode = :lagrangian, regular_centre = true),
        hydro = HydroConfig(gravity = :newtonian),
        radiation = RadiationConfig(enabled = true, ngroups = 6,
                                    edges_ev = collect(DEFAULT_MG6_EDGES_EV)),
        microphysics = MicrophysicsConfig(eos = :free_energy, opacity = :stellar_z0,
                                          kinetics = :lte, include_deuterium = false,
                                          include_h2_ali = false, include_nucnet = true,
                                          include_neutrinos = true),
        convection = ConvectionConfig(enabled = true, alpha_mlt = 1.5, alpha_t = 0.01, fb_eps = 0.0),
        solver = SolverConfig(integrator = :be, theta_be = 1.0, dt_init = 1.0e2, dt_min = 1e-2,
                              dt_max = 1.0e6, newton_tol = 1e-6, newton_max_iter = 25),
    )
    Y_zams = primordial_composition(0.75, 0.25)
    Y_zams[NucNet.IDX[:c12]] = 1e-9 / 12.0
    st, p_out = _polytrope_100z(100, 15.0 * M_SUN, 1.55 * R_SUN, 3.0, cfg_zams; Y_init = Y_zams)
    fill!(st.w, 0.0)
    bg = zeros(6)
    for k in 1:25
        st.T[k] *= 1.0 + 0.30 * (26 - k) / 25.0
        planck_group_fracs!(bg, st.T[k], 6, cfg_zams.radiation.edges_ev)
        for g in 1:6
            st.E[g, k] = max(A_RAD * st.T[k]^4 * bg[g], 1e-200)
        end
    end
    bc = BoundarySpec(inner_kind = :wall, outer_kind = :free, p_outer = p_out,
                      rad_inner = :reflect, rad_outer = :cmb, T_rad_outer = st.T[end])
    return st,cfg_zams,bc
end
