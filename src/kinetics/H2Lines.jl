"""
Tangent-ray Accelerated Lambda Iteration (ALI) H₂ ro-vibrational line radiative transfer
for Titan.jl v2 (1D spherical symmetry, comoving-frame Doppler velocity shifts, continuum
thermalization, zero global state, zero ENV switches).

Features ported from validated Titan v1 `H2Lines.jl` + v2 continuum coupling:
- Comoving-frame Doppler shifts `vb ± μ u` along every tangent ray segment (automatically
  collapsing to symmetric 6-point half-line quadrature when `u == 0` for static speed!).
- Continuum opacity `chi_c` and continuum thermal emissivity `chi_c B_ν(T)` along EVERY
  tangent ray and in the local diagonal ALI operator `Λ*`.
- Exact ALI preconditioning without `max(1 - Λ*, 1e-6)` division: passes `β_eff = 1 - Λ*`
  and `J_eff = max(Jbar - Λ* S_line, 0)` directly into `H2Levels.h2_populations!`.
- Exact statistical-equilibrium energy conservation (`Λ_coll == Λ_net_rad`) and exact LTE
  limit (`Λ_net == 0` identically when isothermal with `I_out = B_ν(T)`).
"""
module H2Lines

using ..Constants: C_LIGHT, H_PLANCK, K_BOLTZ, M_H
using ..H2Levels: H2Model, DEFAULT_H2_MODEL, H2Workspace, h2_populations!

const SQRT_PI = sqrt(π)

# Symmetric 6-point static Doppler quadrature on x = (ν - ν₀)/Δν_D ∈ [0, 3.5]
const _XQ = (0.25, 0.75, 1.30, 1.90, 2.55, 3.25)
const _PHIQ = ntuple(i -> exp(-_XQ[i]^2) / SQRT_PI, 6)
const _WQ = let
    dx = (0.50, 0.525, 0.575, 0.625, 0.675, 0.75)
    s  = 2.0 * sum(dx[i] * _PHIQ[i] for i in 1:6)
    ntuple(i -> 2.0 * dx[i] / s, 6)
end

@inline function _planck_Bnu(ν::Float64, T::Float64)
    x = (H_PLANCK * ν) / (K_BOLTZ * T)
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
Constant-source ray segment. Return outgoing and path-averaged intensities
and the contribution of the local line source to the latter. Use positive
weights to retain weak emission against a dark sky and weak transmission
through an opaque cell. All opacities are per unit length.
"""
@inline function _segment(I, ds, α, S, χc, B)
    χ = α + χc
    τ = χ * ds
    τ == 0 && return (I, I, 0.0)
    source = (α * S + χc * B) / χ
    emitted = -expm1(-τ)
    incoming = emitted / τ
    # 1 - (1 - exp(-τ))/τ loses all significant digits as τ approaches
    # zero. Below 1/64 the first omitted term τ^7/8! is < 6e-18.
    local_weight = τ < 1/64 ?
        τ * evalpoly(τ, (1/2, -1/6, 1/24, -1/120, 1/720, -1/5040)) :
        1 - incoming
    return (I * exp(-τ) + source * emitted,
            I * incoming + source * local_weight, (α / χ) * local_weight)
end

"""
Static (`u == 0`) 1-zone short-characteristic formal solution along tangent rays with
exact continuum `(chi_c, B_c)` coupling.
"""
function _sweep_transition_static!(Jbar_tr::AbstractVector{Float64}, Lstar_tr::AbstractVector{Float64},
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
        k_min = nz + 1
        for k in 1:nz
            if r[k + 1] > p
                k_min = k
                break
            end
        end
        k_min > nz && continue

        for iq in 1:6
            ϕ  = _PHIQ[iq]
            wq = _WQ[iq]
            I_cur = I_out
            # Inward leg: nz → k_min
            for k in nz:-1:k_min
                r_hi = r[k + 1]; r_lo = max(r[k], p)
                ds = sqrt(max(r_hi * r_hi - p * p, 0.0)) - sqrt(max(r_lo * r_lo - p * p, 0.0))
                ds <= 0.0 && continue
                α_l = α_line[k] * ϕ
                I_cur, I_avg, l_loc = _segment(I_cur, ds, α_l, S_line[k], chi_c[k], B_c[k])

                wt = 0.5 * w_ray[ir, k] * wq * ϕ
                Jbar_tr[k]  += wt * I_avg
                Lstar_tr[k] += wt * l_loc
            end
            # Outward leg: k_min → nz
            for k in k_min:nz
                r_hi = r[k + 1]; r_lo = max(r[k], p)
                ds = sqrt(max(r_hi * r_hi - p * p, 0.0)) - sqrt(max(r_lo * r_lo - p * p, 0.0))
                ds <= 0.0 && continue
                α_l = α_line[k] * ϕ
                I_cur, I_avg, l_loc = _segment(I_cur, ds, α_l, S_line[k], chi_c[k], B_c[k])

                wt = 0.5 * w_ray[ir, k] * wq * ϕ
                Jbar_tr[k]  += wt * I_avg
                Lstar_tr[k] += wt * l_loc
            end
        end
    end
    return nothing
end

"""
Comoving-frame (`u != 0`) tangent-ray formal solution with exact observer-frame velocity
bins `vb` shifted by `± μ u_mid` on inward/outward legs (ported from validated v1 `H2Lines.jl`).
"""
function _sweep_transition_vel!(Jbar_tr::AbstractVector{Float64}, Lstar_tr::AbstractVector{Float64},
                                r::AbstractVector{Float64}, u::AbstractVector{Float64},
                                vth::Vector{Float64},
                                α_int::Vector{Float64}, S_line::Vector{Float64},
                                chi_c::AbstractVector{Float64}, B_c::Vector{Float64},
                                I_out::Float64, nz::Int,
                                p_rays::Vector{Float64}, w_ray::Matrix{Float64},
                                vb_grid::Vector{Float64}, dvb::Float64)
    fill!(Jbar_tr, 0.0)
    fill!(Lstar_tr, 0.0)
    nr = length(p_rays)
    nb = length(vb_grid)

    @inbounds for ir in 1:nr
        p = p_rays[ir]
        k_min = nz + 1
        for k in 1:nz
            if r[k + 1] > p
                k_min = k
                break
            end
        end
        k_min > nz && continue

        for ib in 1:nb
            vb = vb_grid[ib]
            I_cur = I_out
            # Inward leg (ray direction -r̂ => comoving shift +μ u)
            for k in nz:-1:k_min
                r_hi = r[k + 1]; r_lo = max(r[k], p)
                zhi = sqrt(max(r_hi * r_hi - p * p, 0.0))
                zlo = sqrt(max(r_lo * r_lo - p * p, 0.0))
                ds  = zhi - zlo
                ds <= 0.0 && continue
                zm  = 0.5 * (zhi + zlo)
                rm  = sqrt(p * p + zm * zm)
                μ   = rm > 0.0 ? zm / rm : 0.0
                wf  = clamp((rm - r[k]) / max(r[k + 1] - r[k], 1e-30), 0.0, 1.0)
                um  = (1.0 - wf) * u[k] + wf * u[k + 1]
                x   = (vb + μ * um) / vth[k]
                ϕ_v = abs(x) < 6.0 ? exp(-x * x) / (SQRT_PI * vth[k]) : 0.0
                α_l = α_int[k] * ϕ_v
                I_cur, I_avg, l_loc = _segment(I_cur, ds, α_l, S_line[k], chi_c[k], B_c[k])

                wt = 0.5 * w_ray[ir, k] * dvb * ϕ_v
                Jbar_tr[k]  += wt * I_avg
                Lstar_tr[k] += wt * l_loc
            end
            # Outward leg (ray direction +r̂ => comoving shift -μ u)
            for k in k_min:nz
                r_hi = r[k + 1]; r_lo = max(r[k], p)
                zhi = sqrt(max(r_hi * r_hi - p * p, 0.0))
                zlo = sqrt(max(r_lo * r_lo - p * p, 0.0))
                ds  = zhi - zlo
                ds <= 0.0 && continue
                zm  = 0.5 * (zhi + zlo)
                rm  = sqrt(p * p + zm * zm)
                μ   = rm > 0.0 ? zm / rm : 0.0
                wf  = clamp((rm - r[k]) / max(r[k + 1] - r[k], 1e-30), 0.0, 1.0)
                um  = (1.0 - wf) * u[k] + wf * u[k + 1]
                x   = (vb - μ * um) / vth[k]
                ϕ_v = abs(x) < 6.0 ? exp(-x * x) / (SQRT_PI * vth[k]) : 0.0
                α_l = α_int[k] * ϕ_v
                I_cur, I_avg, l_loc = _segment(I_cur, ds, α_l, S_line[k], chi_c[k], B_c[k])

                wt = 0.5 * w_ray[ir, k] * dvb * ϕ_v
                Jbar_tr[k]  += wt * I_avg
                Lstar_tr[k] += wt * l_loc
            end
        end
    end
    return nothing
end

"""
    solve_h2_ali!(ws, r, T, nH, nH2, nHe, nHp, ne, chi_c; u=nothing, T_cmb=54.5, ...)

Solve coupled 1D spherical tangent-ray ALI H₂ line transfer + statistical equilibrium
including continuum opacity `chi_c[k]` [cm⁻¹], continuum Planck emission `chi_c B_ν(T)`,
and optional radial velocity field `u[1..nz+1]` [cm s⁻¹] (comoving-frame Doppler shifts).

Populates `ws.pops`, `ws.Jbar`, `ws.Λ_net` [erg cm⁻³ s⁻¹], and `ws.Λ_coll` [erg cm⁻³ s⁻¹]
and returns `converged`, `niters`, and the maximum absolute population change
`max_dp`. Check convergence explicitly. The two cooling estimates use the same
final mean intensities, so agreement alone cannot establish transport accuracy.
"""
function solve_h2_ali!(ws::H2ALIWorkspace,
                       r::AbstractVector{Float64}, T::AbstractVector{Float64},
                       nH::AbstractVector{Float64}, nH2::AbstractVector{Float64},
                       nHe::AbstractVector{Float64}, nHp::AbstractVector{Float64},
                       ne::AbstractVector{Float64}, chi_c::AbstractVector{Float64};
                       u::Union{Nothing,AbstractVector{Float64}} = nothing,
                       T_cmb::Float64 = 54.5, model::H2Model = DEFAULT_H2_MODEL,
                       C_deexc_zones::Union{Nothing,Vector{Matrix{Float64}}} = nothing,
                       max_iter::Int = 15, tol::Float64 = 1e-4, warm_start::Bool = false)
    nz     = ws.nz
    levels = model.levels
    trans  = model.transitions
    nlev   = ws.nlev
    ntrans = ws.ntrans

    # The sweeps use @inbounds. Reject mismatched tables and grids before
    # touching the previous solution, including a caller's warm start.
    nlev == length(levels) && ntrans == length(trans) ||
        throw(DimensionMismatch("ALI workspace and line model differ"))
    length(r) == nz+1 && (u === nothing || length(u) == nz+1) &&
        all(v -> length(v) == nz, (T,nH,nH2,nHe,nHp,ne,chi_c)) ||
        throw(DimensionMismatch("ALI requires nz shells and nz+1 interfaces"))
    if C_deexc_zones !== nothing
        length(C_deexc_zones) == nz && all(c -> size(c) == (nlev,nlev), C_deexc_zones) ||
            throw(DimensionMismatch("Expected one square collision matrix per zone"))
    end
    nz > 0 && max_iter > 0 && 0 < tol < Inf || throw(ArgumentError("Invalid ALI dimensions or convergence controls"))
    all(t -> 0 < t < Inf,T) && 0 <= T_cmb < Inf || throw(ArgumentError("Invalid ALI temperature"))
    all(isfinite,r) && r[1] >= 0 && all(k -> r[k] < r[k+1],1:nz) ||
        throw(ArgumentError("ALI radii must increase"))
    all(v -> all(x -> 0 <= x < Inf,v), (nH,nH2,nHe,nHp,ne,chi_c)) ||
        throw(ArgumentError("Invalid ALI density or continuum extinction"))
    u === nothing || all(isfinite,u) || throw(ArgumentError("Invalid ALI velocity"))

    # Impact-parameter ray grid (core ray + tangent ray per shell midpoint)
    p_rays = Vector{Float64}(undef, nz + 1)
    p_rays[1] = 0.0
    @inbounds for k in 1:nz
        p_rays[k + 1] = 0.5 * (r[k] + r[k + 1])
    end
    nr = length(p_rays)

    # Exact μ-shell angular quadrature weights w_ray[ir, k] summing to 1.0 in every zone k
    w_ray = zeros(Float64, nr, nz)
    @inbounds for k in 1:nz
        rc = 0.5 * (r[k] + r[k + 1])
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
            for idx in 1:nm
                μ_hi = idx == 1  ? 1.0 : 0.5 * (m_list[idx - 1] + m_list[idx])
                μ_lo = idx == nm ? 0.0 : 0.5 * (m_list[idx] + m_list[idx + 1])
                w_ray[i_list[idx], k] = max(μ_hi - μ_lo, 0.0)
            end
            sw = sum(w_ray[i_list[idx], k] for idx in 1:nm)
            if sw > 0.0
                for idx in 1:nm
                    w_ray[i_list[idx], k] /= sw
                end
            end
        end
    end

    # Thermal Doppler widths v_th = √(2 kT / (2 m_H)) = √(kT / m_H) [cm s⁻¹]
    vth = [sqrt(K_BOLTZ * T[k] / M_H) for k in 1:nz]
    dnu_over_nu = [vth[k] / C_LIGHT for k in 1:nz]

    # Check if radial velocity field is non-trivial
    use_vel = false
    vb_grid = Float64[]
    dvb = 0.0
    if u !== nothing
        umax = maximum(abs, u)
        vth_min = minimum(vth)
        if umax > 0.05 * vth_min
            use_vel = true
            v_span = umax + 4.0 * maximum(vth)
            dvb    = 0.35 * vth_min
            # Bound the half-grid before integer conversion. The established
            # 25..201 bin budget is unchanged even for extreme velocity spans.
            nb     = 2 * ceil(Int, clamp(v_span / dvb, 12, 100)) + 1
            vb_grid = collect(range(-v_span, v_span; length = nb))
            dvb     = vb_grid[2] - vb_grid[1]
        end
    end

    # Initialize populations to Boltzmann LTE if not warm-starting
    if !warm_start || sum(ws.pops) <= 0.0
        @inbounds for k in 1:nz
            kT = K_BOLTZ * T[k]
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

    nit = 0
    max_dp = Inf
    for iter in 1:max_iter
        nit = iter
        # 1. Formal solution for all active H₂ transitions (with continuum chi_c + optional velocity u)
        @inbounds for it in 1:ntrans
            tr = trans[it]
            I_out = _planck_Bnu(tr.ν, T_cmb)
            for k in 1:nz
                B_c[k] = _planck_Bnu(tr.ν, T[k])
                nu     = nH2[k] * ws.pops[tr.u, k]
                nl     = nH2[k] * ws.pops[tr.l, k]
                denom  = nl * tr.Blu - nu * tr.Bul
                if denom > 0.0
                    if use_vel
                        # Integrated line opacity in velocity units: α_int * ϕ_v(v) = (h ν / 4π) denom * (c / ν) * ϕ_v
                        α_line[k] = (H_PLANCK * C_LIGHT / (4.0 * π)) * denom
                    else
                        dνD = tr.ν * dnu_over_nu[k]
                        α_line[k] = (H_PLANCK * tr.ν / (4.0 * π * dνD)) * denom
                    end
                    S_line[k] = (nu * tr.Aul) / denom
                else
                    α_line[k] = 0.0
                    S_line[k] = B_c[k]
                end
            end
            if use_vel
                _sweep_transition_vel!(Jbar_tr, Lstr_tr, r, u, vth, α_line, S_line,
                                       chi_c, B_c, I_out, nz, p_rays, w_ray, vb_grid, dvb)
            else
                _sweep_transition_static!(Jbar_tr, Lstr_tr, r, α_line, S_line,
                                          chi_c, B_c, I_out, nz, p_rays, w_ray)
            end
            for k in 1:nz
                ws.Jbar[it, k]  = Jbar_tr[k]
                ws.Lstar[it, k] = clamp(Lstr_tr[k], 0.0, 1.0)
            end
        end

        # 2. Exact preconditioned ALI population update (NO division by (1 - Λ*)!):
        #    A_ul + B_ul (Λ* S + J_eff) - (n_l/n_u) B_lu (Λ* S + J_eff)
        #    === A_ul (1 - Λ*) + B_ul J_eff - (n_l/n_u) B_lu J_eff!
        max_dp = 0.0
        @inbounds for k in 1:nz
            for i in 1:nlev; p_old[i] = ws.pops[i, k]; end
            for it in 1:ntrans
                tr = trans[it]
                Ls = ws.Lstar[it, k]
                nu = ws.pops[tr.u, k]
                nl = ws.pops[tr.l, k]
                den = nl * tr.Blu - nu * tr.Bul
                Sl  = den > 0.0 ? (nu * tr.Aul) / den : _planck_Bnu(tr.ν, T[k])
                β_eff[it] = max(1.0 - Ls, 0.0)
                J_eff[it] = max(ws.Jbar[it, k] - Ls * Sl, 0.0)
            end
            C_k = C_deexc_zones === nothing ? nothing : C_deexc_zones[k]
            res = h2_populations!(p_new, ws.h2ws, T[k], nH[k], nH2[k], nHe[k], nHp[k], ne[k];
                                  model, C_deexc = C_k, Jbar = J_eff, β_esc = β_eff)
            for i in 1:nlev
                dp = abs(p_new[i] - p_old[i])
                max_dp = max(max_dp, dp)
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
        C_k = C_deexc_zones === nothing ? nothing : C_deexc_zones[k]
        res = h2_populations!(p_new, ws.h2ws, T[k], nH[k], nH2[k], nHe[k], nHp[k], ne[k];
                              model, C_deexc = C_k, Jbar = Jcol)
        ws.Λ_net[k]  = nH2[k] * res.Λ_rad
        ws.Λ_coll[k] = nH2[k] * res.Λ_coll
    end
    return (niters = nit, max_dp = max_dp, converged = max_dp < tol)
end

export H2ALIWorkspace, solve_h2_ali!

end # module H2Lines
