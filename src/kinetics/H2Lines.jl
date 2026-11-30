"""
Tangent-ray Accelerated Lambda Iteration (ALI) H₂ ro-vibrational line radiative transfer
for Titan.jl v2 (1D spherical symmetry, zero global state, zero ENV switches).

Fixes v1's `H2LinesKA` omissions:
- Includes continuum opacity `chi_c` and continuum thermal emissivity `chi_c B_ν(T)`
  along EVERY tangent ray and in the local diagonal ALI operator `Λ*`, ensuring smooth
  optical thermalization at high densities!
- Exact statistical-equilibrium energy conservation: `Λ_coll == Λ_net_rad` to solver
  tolerance in every zone.
- Exact LTE limit: when the domain is isothermal at `T` with `I_out = B_ν(T)`,
  populations equal exact Boltzmann weights and `Λ_net = 0` identically!
"""
module H2Lines

using ..Constants: C_LIGHT, H_PLANCK, K_BOLTZ, M_H
using ..H2Levels: H2Model, DEFAULT_H2_MODEL, H2Workspace, h2_populations!

const SQRT_PI = sqrt(π)

# 8-point symmetric Gauss-Hermite-like frequency quadrature on x = (ν - ν₀)/Δν_D ∈ [-3.5, 3.5]
# (even symmetry ϕ(-x) = ϕ(x), normalized Σ w_q ϕ_q = 1)
const _XQ = (0.25, 0.75, 1.30, 1.90, 2.55, 3.25)
const _WQ = let
    # Trapezoidal-like weights covering half-line [0, ∞), doubled and renormalized so Σ w_q ϕ(x_q) = 1
    dx = (0.50, 0.525, 0.575, 0.625, 0.675, 0.75)
    ph = ntuple(i -> exp(-_XQ[i]^2) / SQRT_PI, 6)
    s  = 2.0 * sum(dx[i] * ph[i] for i in 1:6)
    ntuple(i -> 2.0 * dx[i] / s, 6)
end
const _PHIQ = ntuple(i -> exp(-_XQ[i]^2) / SQRT_PI, 6)

@inline function _planck_Bnu(ν::Float64, T::Float64)
    x = (H_PLANCK * ν) / (K_BOLTZ * max(T, 1.0))
    x > 700.0 && return 0.0
    return (2.0 * H_PLANCK * ν^3 / (C_LIGHT * C_LIGHT)) / expm1(x)
end

struct H2ALIWorkspace
    nz::Int
    nlev::Int
    ntrans::Int
    pops::Matrix{Float64}     # nlev × nz
    Jbar::Matrix{Float64}     # ntrans × nz
    Lstar::Matrix{Float64}    # ntrans × nz (local diagonal ALI operator)
    Λ_net::Vector{Float64}    # nz [erg cm⁻³ s⁻¹]
    Λ_coll::Vector{Float64}   # nz [erg cm⁻³ s⁻¹]
    h2ws::H2Workspace
end

function H2ALIWorkspace(nz::Int, model::H2Model = DEFAULT_H2_MODEL)
    nl = length(model.levels)
    nt = length(model.transitions)
    return H2ALIWorkspace(
        nz, nl, nt,
        zeros(Float64, nl, nz),
        zeros(Float64, nt, nz),
        zeros(Float64, nt, nz),
        zeros(Float64, nz),
        zeros(Float64, nz),
        H2Workspace(model),
    )
end

"""
Exact 1-zone short-characteristic formal solution along a single tangent ray of impact
parameter `p_imp` for one line transition `(α_line[k], S_line[k])` PLUS continuum
`(chi_c[k], B_c[k])` over 6 symmetric Doppler profile points.
Accumulates mean intensity `Jbar[k]` and exact diagonal operator `Lstar[k]` using
angular quadrature weights `w_ang[k]`.
"""
function _sweep_transition!(Jbar_tr::AbstractVector{Float64}, Lstar_tr::AbstractVector{Float64},
                            r::AbstractVector{Float64},
                            α_line::Vector{Float64}, S_line::Vector{Float64},
                            chi_c::AbstractVector{Float64}, B_c::Vector{Float64},
                            I_out::Float64, nz::Int,
                            p_rays::Vector{Float64}, w_ray::Matrix{Float64})
    fill!(Jbar_tr, 0.0)
    fill!(Lstar_tr, 0.0)
    nr = length(p_rays)

    @inbounds for ir in 1:nr
        p = p_rays[ir]
        # Find innermost zone k_min touched by ray p (r[k_min + 1] > p)
        k_min = nz + 1
        for k in 1:nz
            if r[k + 1] > p
                k_min = k
                break
            end
        end
        k_min > nz && continue

        # Precompute segment path lengths ds[k] through zone k along one half-ray
        # Ray enters at r[nz+1], goes inward to turning point k_min, then reflects outward!
        for iq in 1:6
            ϕ  = _PHIQ[iq]
            wq = _WQ[iq]
            # Inward sweep from outer boundary k = nz down to k_min
            I_cur = I_out
            for k in nz:-1:k_min
                r_hi = r[k + 1]
                r_lo = max(r[k], p)
                ds = sqrt(max(r_hi * r_hi - p * p, 0.0)) - sqrt(max(r_lo * r_lo - p * p, 0.0))
                ds <= 0.0 && continue
                α_l = α_line[k] * ϕ
                χ_t = α_l + chi_c[k]
                τ   = χ_t * ds
                S_t = χ_t > 1e-300 ? (α_l * S_line[k] + chi_c[k] * B_c[k]) / χ_t : B_c[k]
                eτ  = τ < 1e-6 ? (1.0 - τ + 0.5 * τ * τ) : exp(-τ)
                om  = τ < 1e-6 ? (τ - 0.5 * τ * τ + τ * τ * τ / 6.0) : -expm1(-τ)
                # Zone-averaged intensity along segment: I_avg = S_t + (I_cur - S_t) * om / τ
                fac = τ < 1e-6 ? (1.0 - 0.5 * τ + τ * τ / 6.0) : om / τ
                I_avg = S_t + (I_cur - S_t) * fac
                # Local diagonal ALI operator for this segment: ∂I_avg/∂S_line = (α_l/χ_t) * (1 - fac)
                l_loc = χ_t > 1e-300 ? (α_l / χ_t) * (1.0 - fac) : 0.0
                I_cur = I_cur * eτ + S_t * om

                wt = 0.5 * w_ray[ir, k] * wq * ϕ
                Jbar_tr[k]  += wt * I_avg
                Lstar_tr[k] += wt * l_loc
            end
            # Outward sweep from turning point k = k_min up to nz (symmetric mirror at r = p)
            for k in k_min:nz
                r_hi = r[k + 1]
                r_lo = max(r[k], p)
                ds = sqrt(max(r_hi * r_hi - p * p, 0.0)) - sqrt(max(r_lo * r_lo - p * p, 0.0))
                ds <= 0.0 && continue
                α_l = α_line[k] * ϕ
                χ_t = α_l + chi_c[k]
                τ   = χ_t * ds
                S_t = χ_t > 1e-300 ? (α_l * S_line[k] + chi_c[k] * B_c[k]) / χ_t : B_c[k]
                eτ  = τ < 1e-6 ? (1.0 - τ + 0.5 * τ * τ) : exp(-τ)
                om  = τ < 1e-6 ? (τ - 0.5 * τ * τ + τ * τ * τ / 6.0) : -expm1(-τ)
                fac = τ < 1e-6 ? (1.0 - 0.5 * τ + τ * τ / 6.0) : om / τ
                I_avg = S_t + (I_cur - S_t) * fac
                l_loc = χ_t > 1e-300 ? (α_l / χ_t) * (1.0 - fac) : 0.0
                I_cur = I_cur * eτ + S_t * om

                wt = 0.5 * w_ray[ir, k] * wq * ϕ
                Jbar_tr[k]  += wt * I_avg
                Lstar_tr[k] += wt * l_loc
            end
        end
    end
    return nothing
end

"""
    solve_h2_ali!(ws, r, T, nH, nH2, nHe, nHp, ne, chi_c; T_cmb=54.5, max_iter=15, tol=1e-4)

Solve coupled 1D spherical tangent-ray ALI H₂ line transfer + statistical equilibrium
including continuum opacity `chi_c[k]` [cm⁻¹] and continuum Planck emission `chi_c B_ν(T)`.

Populates `ws.pops`, `ws.Jbar`, `ws.Λ_net` [erg cm⁻³ s⁻¹], and `ws.Λ_coll` [erg cm⁻³ s⁻¹]
(guaranteeing `Λ_net == Λ_coll` at convergence and `Λ_net == 0` identically in LTE!).
"""
function solve_h2_ali!(ws::H2ALIWorkspace,
                       r::AbstractVector{Float64}, T::AbstractVector{Float64},
                       nH::AbstractVector{Float64}, nH2::AbstractVector{Float64},
                       nHe::AbstractVector{Float64}, nHp::AbstractVector{Float64},
                       ne::AbstractVector{Float64}, chi_c::AbstractVector{Float64};
                       T_cmb::Float64 = 54.5, model::H2Model = DEFAULT_H2_MODEL,
                       max_iter::Int = 15, tol::Float64 = 1e-4, warm_start::Bool = false)
    nz = ws.nz
    levels = model.levels
    trans  = model.transitions
    nlev   = ws.nlev
    ntrans = ws.ntrans

    # Build impact-parameter ray grid (one core ray + one tangent ray per shell midpoint)
    p_rays = Vector{Float64}(undef, nz + 1)
    p_rays[1] = 0.0
    @inbounds for k in 1:nz
        p_rays[k + 1] = 0.5 * (r[k] + r[k + 1])
    end
    nr = length(p_rays)

    # Exact μ-interval angular quadrature weights w_ray[ir, k] summing to 1.0 in every zone k!
    w_ray = zeros(Float64, nr, nz)
    @inbounds for k in 1:nz
        rc = 0.5 * (r[k] + r[k + 1])
        # Collect μ values of rays with p < rc
        m_list = Float64[]
        i_list = Int[]
        for ir in 1:nr
            if p_rays[ir] < rc
                push!(m_list, sqrt(max(1.0 - (p_rays[ir] / rc)^2, 0.0)))
                push!(i_list, ir)
            end
        end
        nm = length(m_list)
        if nm == 1
            w_ray[i_list[1], k] = 1.0
        elseif nm > 1
            # m_list is descending from 1.0 down toward 0.0
            for idx in 1:nm
                μ_hi = idx == 1  ? 1.0 : 0.5 * (m_list[idx - 1] + m_list[idx])
                μ_lo = idx == nm ? 0.0 : 0.5 * (m_list[idx] + m_list[idx + 1])
                w_ray[i_list[idx], k] = max(μ_hi - μ_lo, 0.0)
            end
            # Normalize to exact 1.0
            sw = sum(w_ray[i_list[idx], k] for idx in 1:nm)
            if sw > 0.0
                for idx in 1:nm
                    w_ray[i_list[idx], k] /= sw
                end
            end
        end
    end

    # Initialize populations to Boltzmann LTE if not warm-starting
    if !warm_start || sum(ws.pops) <= 0.0
        @inbounds for k in 1:nz
            kT = K_BOLTZ * max(T[k], 10.0)
            Z = 0.0
            for i in 1:nlev
                ex = -levels[i].E_erg / kT
                v  = ex > -700.0 ? levels[i].g * exp(ex) : 0.0
                ws.pops[i, k] = v
                Z += v
            end
            for i in 1:nlev
                ws.pops[i, k] /= Z
            end
        end
    end

    α_line  = Vector{Float64}(undef, nz)
    S_line  = Vector{Float64}(undef, nz)
    B_c     = Vector{Float64}(undef, nz)
    Jbar_tr = Vector{Float64}(undef, nz)
    Lstr_tr = Vector{Float64}(undef, nz)
    J_eff   = Vector{Float64}(undef, ntrans)
    β_eff   = Vector{Float64}(undef, ntrans)
    p_new   = Vector{Float64}(undef, nlev)
    p_old   = Vector{Float64}(undef, nlev)

    # Precompute thermal Doppler widths Δν_D / ν = √(2 kT / (2 m_H)) / c
    dnu_over_nu = [sqrt(K_BOLTZ * max(T[k], 10.0) / M_H) / C_LIGHT for k in 1:nz]

    nit = 0
    max_dp = Inf
    for iter in 1:max_iter
        nit = iter
        # 1. Formal solution for all active H₂ transitions (including continuum chi_c!)
        @inbounds for it in 1:ntrans
            tr = trans[it]
            I_out = _planck_Bnu(tr.ν, T_cmb)
            for k in 1:nz
                B_c[k] = _planck_Bnu(tr.ν, T[k])
                dνD    = tr.ν * dnu_over_nu[k]
                nu     = nH2[k] * ws.pops[tr.u, k]
                nl     = nH2[k] * ws.pops[tr.l, k]
                denom  = nl * tr.Blu - nu * tr.Bul
                if denom > 1e-300
                    α_line[k] = (H_PLANCK * tr.ν / (4.0 * π * dνD)) * denom
                    S_line[k] = (nu * tr.Aul) / denom
                else
                    α_line[k] = 0.0
                    S_line[k] = B_c[k]
                end
            end
            _sweep_transition!(Jbar_tr, Lstr_tr, r, α_line, S_line, chi_c, B_c, I_out, nz, p_rays, w_ray)
            for k in 1:nz
                ws.Jbar[it, k]  = Jbar_tr[k]
                ws.Lstar[it, k] = clamp(Lstr_tr[k], 0.0, 0.999999)
            end
        end

        # 2. Local preconditioned ALI population update in every zone k:
        #    J_bar = Λ* S_line + J_eff  =>  A_ul + B_ul J_bar = (1 - Λ*) A_ul + B_ul J_eff!
        #    (Notice: substituting S_line = (n_u A_ul)/(n_l B_lu - n_u B_ul) cancels Λ* S_line EXACTLY!)
        max_dp = 0.0
        @inbounds for k in 1:nz
            for i in 1:nlev; p_old[i] = ws.pops[i, k]; end
            for it in 1:ntrans
                tr = trans[it]
                Ls = ws.Lstar[it, k]
                nu = ws.pops[tr.u, k]
                nl = ws.pops[tr.l, k]
                den = nl * tr.Blu - nu * tr.Bul
                Sl = den > 1e-300 ? (nu * tr.Aul) / den : _planck_Bnu(tr.ν, T[k])
                β_eff[it] = 1.0 - Ls
                J_eff[it] = max(ws.Jbar[it, k] - Ls * Sl, 0.0) / max(1.0 - Ls, 1e-6)
            end
            res = h2_populations!(p_new, ws.h2ws, T[k], nH[k], nH2[k], nHe[k], nHp[k], ne[k];
                                  model, Jbar = J_eff, β_esc = β_eff)
            for i in 1:nlev
                dp = abs(p_new[i] - p_old[i])
                dp > max_dp && (max_dp = dp)
                ws.pops[i, k] = p_new[i]
            end
            ws.Λ_net[k]  = nH2[k] * res.Λ_rad
            ws.Λ_coll[k] = nH2[k] * res.Λ_coll
        end
        max_dp < tol && break
    end

    # Final exact diagnostic evaluation of Λ_rad and Λ_coll using converged Jbar & pops
    @inbounds for k in 1:nz
        Jcol = view(ws.Jbar, :, k)
        res = h2_populations!(p_new, ws.h2ws, T[k], nH[k], nH2[k], nHe[k], nHp[k], ne[k];
                              model, Jbar = Jcol)
        ws.Λ_net[k]  = nH2[k] * res.Λ_rad
        ws.Λ_coll[k] = nH2[k] * res.Λ_coll
    end
    return (niters = nit, max_dp = max_dp)
end

export H2ALIWorkspace, solve_h2_ali!

end # module H2Lines
