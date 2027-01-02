"""
Matrix-free Newton-Krylov solver with colored ForwardDiff block-pentadiagonal
preconditioner (`BlockSolver.PentaSolver`) and per-equation AD-vs-FD Jacobian gate (`nkcheck`).

Design invariants:
- Exact directional derivative `J·v` via single ForwardDiff dual-number pass.
- Colored 5-color ForwardDiff assembly of the block-pentadiagonal preconditioner `J_b`
  (zero hand-coded analytical Jacobian bugs!).
- Right-preconditioned GMRES with Ruiz-equilibrated `PentaSolver`, plus Armijo/backtracking
  line search on scaled residual norm, with a Cauchy (steepest-descent) step when Newton backtracking is exhausted.
- Hard CI Gate 1 (`nkcheck`): verifies `|J_AD · v - J_FD · v|` per equation & zone < 1e-6.
"""
module NewtonKrylov

Base.Experimental.@optlevel 1

using LinearAlgebra
using ForwardDiff
using ForwardDiff: Dual, value, partials
using ..Constants: C_LIGHT, EV_ERG, M_H, M_HE, G_NEWTON, A_RAD,
                   _NKJvTag, _NKBandTag, _BAND_CHUNK, _NKJvDual, _NKBandDual
using ..Config: TitanConfig
using ..State: SimState
using ..MeshMotion: is_spherical, face_area, zone_volume
using ..BlockSolver: PentaSolver, factorize!, solve!
using ..FreeEnergyEOS: EOSConvergenceError
using ..NucNet: NS as NNUC_NS, ZZ as NUC_ZZ, AA as NUC_AA, I_P, I_D, I_HE3, I_HE4
using ..PrimordialNet: I_HP, I_H2, I_HEP, I_HEPP, I_DP, I_HD, unpack_species_softmax
using ..LinearResponse: LRespCache
using ..Residuals: fixed_radius, inner_velocity, outer_velocity, NUCLEAR_MIN_T,
                   BoundarySpec, EqLayout, NewtonScales, OldStageData, idx_E, idx_F,
                   SIMPLEX_COMP_MIN, _clamp_simplex_pair, _invert_stage_simplex_weight,
                   _resid_ws, comp_moments, _ir_update,
                   compute_scales, posmap, apply_update!, precomp_nuc_eos, residual!,
                   polish_ynuc_at_trial!

# Only an ordinary step convergence exit can spend the remaining update
# budget on a thermal correction. Keep the actual scales of this solve.
struct StepCheck
    scale::Vector{Float64}
    combined::Vector{Bool}
    trace_weight::Float64
    cap::Float64
end

"""Preallocated workspace for colored ForwardDiff Jacobian assembly and GMRES."""
mutable struct NKWorkspace
    neqn::Int
    nb::Int
    n::Int
    R0::Vector{Float64}
    R_try::Vector{Float64}
    δ::Vector{Float64}
    E::NTuple{5,Array{Float64,3}}
    Fjmax::Vector{Float64}   # max_c |∂F_tdc[j]/∂δ_c| (TDC operator inside the FB row j), from the band assembly
    F0_tdc::Vector{Float64}  # primal TDC operator F_tdc[j] at δ = 0, from the band assembly
    EF_tdc::NTuple{5,Matrix{Float64}} # banded ∂F_tdc[j]/∂δ_c rows (neqn × nb), from the band assembly
    penta::PentaSolver
    # GMRES Arnoldi buffers
    V::Matrix{Float64}
    Z::Matrix{Float64}
    H::Matrix{Float64}
    cs::Vector{Float64}
    sn::Vector{Float64}
    g::Vector{Float64}
    w::Vector{Float64}
    y::Vector{Float64}
    # Cauchy-step buffers (filled before use)
    ωr::Vector{Float64}
    gdir::Vector{Float64}
    Jg::Vector{Float64}
    ωm::Vector{Float64}      # merit-norm row factors of the current Newton iteration
    ωg::Vector{Float64}      # Jacobian-row-max (`1/row_jmax`) GMRES row factors (prevents Fjmax/s_w dilution on TDC w=0 rows)
    ωe::Vector{Float64}      # regularized positive-definite GMRES row factors (floor on zero-weight rows)
    # Jv is preallocated; unified 25-wide band buffers grow on first use and reuse across iterations.
    δd_jv::Vector{_NKJvDual}
    Rd_jv::Vector{_NKJvDual}
    Fd_jv::Vector{_NKJvDual}
    δd_band::Vector{_NKBandDual}
    Rd_band::Vector{_NKBandDual}
    Fd_band::Vector{_NKBandDual}
    # Shamanskii preconditioner scale-ratio buffers, cross-stage Bank+85 state & assembly diagnostics
    s_band::Vector{Float64}
    s_cur::Vector{Float64}
    p_scale::Vector{Float64}
    r_scale::Vector{Float64}
    row_mer_saved::Vector{Float64}
    row_jmax_saved::Vector{Float64}
    w_reg_saved::Vector{UInt8}
    w_val_saved::Vector{Float64}
    rad_therm_saved::Vector{Bool}
    floor_mask::Vector{Bool}
    floor_mask_saved::Vector{Bool}
    have_saved_band::Bool
    saved_theta_dt::Float64
    saved_theta::Float64
    n_band_assem::Int
    n_band_reuse::Int
    gmres_total::Int
    next_limiter::Symbol
    used_cross_stage_step::Bool
    # Saved with the band, never with a physical checkpoint.
    lw_factor::Union{Nothing,NamedTuple}
    step_check::Union{Nothing,StepCheck}
    dt_nl_cap::Float64
    last_init_dmax::Float64
    last_stage_theta::Float64
    last_stage_d0::Float64
    last_fail_reason::Symbol
    last_fail_row::Int
    bleach_fold_detected::Bool
    bleach_dt_est::Float64
end

"""Process-wide count of Cauchy-step fallbacks entered (diagnostic only; read after a run)."""
const NCAUCHY_TOTAL = Threads.Atomic{Int}(0)

function NKWorkspace(neqn::Int, nb::Int; max_gmres::Int = 40)
    n = neqn * nb
    E = ntuple(_ -> zeros(Float64, neqn, neqn, nb), 5)
    EF_tdc = ntuple(_ -> zeros(Float64, neqn, nb), 5)
    return NKWorkspace(
        neqn, nb, n,
        zeros(n), zeros(n), zeros(n),
        E, zeros(nb), zeros(nb), EF_tdc, PentaSolver(neqn, nb),
        zeros(n, max_gmres + 1), zeros(n, max_gmres),
        zeros(max_gmres + 1, max_gmres),
        zeros(max_gmres), zeros(max_gmres),
        zeros(max_gmres + 1), zeros(n), zeros(max_gmres),
        zeros(n), zeros(n), zeros(n), zeros(n), zeros(n), zeros(n),
        Vector{_NKJvDual}(undef, n), Vector{_NKJvDual}(undef, n), Vector{_NKJvDual}(undef, nb),
        _NKBandDual[], _NKBandDual[], _NKBandDual[],
        ones(n), ones(n), ones(n), ones(n), zeros(n), zeros(n), zeros(UInt8, nb), zeros(nb),
        Vector{Bool}(falses(max(nb - 1, 0))),
        falses(n), falses(n),
        false, 0.0, 0.0, 0, 0, 0, :initial, false, nothing, nothing, Inf, 0.0, 0.0, 0.0, :none, 0, false, Inf,
    )
end

"""
Exact directional derivative `Jv = (∂R/∂δ)|_{δ=0} · v` via a single ForwardDiff pass.
"""
function jv_ad!(Jv::AbstractVector{Float64}, v::AbstractVector{Float64},
                st::SimState, old::OldStageData, sc::NewtonScales,
                cfg::TitanConfig, bc::BoundarySpec, L::EqLayout,
                dt::Float64, θ::Float64;
                u_grid_prescribed = nothing,
                eos_nuc_pre = nothing,
                lresp_mode::Int = 2,
                freeze_nonlocal::Bool = false,
                nk::Union{Nothing,NKWorkspace} = nothing,
                act_tdc_mask::Union{Nothing,BitVector} = nothing)
    n = length(v)
    nb = st.nz + 1
    D = Dual{ForwardDiff.Tag{_NKJvTag,Float64},Float64,1}
    δd = (nk !== nothing && length(nk.δd_jv) == n) ? (nk.δd_jv::Vector{D}) : Vector{D}(undef, n)
    @inbounds for i in 1:n
        δd[i] = D(0.0, ForwardDiff.Partials((v[i],)))
    end
    Rd = (nk !== nothing && length(nk.Rd_jv) == n) ? (nk.Rd_jv::Vector{D}) : Vector{D}(undef, n)
    has_act_tdc = act_tdc_mask !== nothing && L.iw > 0 && length(act_tdc_mask) == nb && any(act_tdc_mask)
    Fd_jv = has_act_tdc ? ((nk !== nothing && length(nk.Fd_jv) == nb) ? (nk.Fd_jv::Vector{D}) : Vector{D}(undef, nb)) : nothing
    residual!(Rd, δd, st, old, sc, cfg, bc, L, dt, θ;
              u_grid_prescribed, eos_nuc_pre, lresp_mode, freeze_nonlocal, tdc_F_out = Fd_jv)
    @inbounds for i in 1:n
        Jv[i] = partials(Rd[i], 1)
    end
    if has_act_tdc && Fd_jv !== nothing
        @inbounds for j in 2:st.nz
            if act_tdc_mask[j]
                Jv[(j - 1) * L.neqn + L.iw] = partials(Fd_jv[j], 1)
            end
        end
    end
    return Jv
end

const _BAND_ZERO_P = ForwardDiff.Partials{_BAND_CHUNK,Float64}(ntuple(_ -> 0.0, Val(_BAND_CHUNK)))
const _BAND_UNIT_P = ntuple(j -> ForwardDiff.Partials{_BAND_CHUNK,Float64}(ntuple(i -> i == j ? 1.0 : 0.0, Val(_BAND_CHUNK))), Val(_BAND_CHUNK))

include("BandAssembly.jl")
include("AngularPreconditioner.jl")
include("LWResponse.jl")
include("GMRES.jl")
include("NewtonScaling.jl")
# An already satisfied fixed-face equation has an exactly zero Newton
# increment. Krylov roundoff and especially an unconstrained Cauchy direction
# can move these faces through coupling to the other equations. Restrict the
# direction before measuring it or evaluating a trial. Leave a displaced
# initial guess free to solve its radius or velocity equation. Never reset a checkpoint.
@inline function _restrict_grid_step!(direction, st, old, cfg, bc, L)
    nb = st.nz + 1
    if st.u[1] == inner_velocity(cfg, bc)
        direction[L.iu] = 0.0
    end
    prescribed_u = outer_velocity(bc)
    if prescribed_u !== nothing && st.u[nb] == prescribed_u
        direction[(nb - 1) * L.neqn + L.iu] = 0.0
    end
    @inbounds for j in 1:nb
        if fixed_radius(cfg, bc, j, nb) && st.r[j] == old.r[j]
            direction[(j - 1) * L.neqn + L.ir] = 0.0
        end
    end
    return nothing
end

@noinline function _trial_merit!(st_try::SimState, st::SimState, nk::NKWorkspace, δ_zero::Vector{Float64},
                       sc_it::NewtonScales, old::OldStageData, cfg::TitanConfig, bc::BoundarySpec,
                       L::EqLayout, dt::Float64, θ::Float64, α::Float64, underflow_guard::Float64,
                       u_grid_prescribed, tpre_it, row_mer::Vector{Float64}, w_row::Vector{Float64};
                       remap_x::Bool = false,
                       exp_drain_x::Bool = true)
    copyto!(st_try, st)
    apply_update!(st_try, nk.δ, sc_it, L; α = α, underflow_guard = underflow_guard)
    if remap_x && !exp_drain_x && !isempty(st.E_lo)
        n_ir = min(L.ng, size(st.E_lo, 1))
        fmask_ir = nk.floor_mask
        @inbounds for k in 1:st.nz
            off = (k - 1) * L.neqn
            for g in 1:n_ir
                idx = off + L.iE0 + 2 * g - 1
                fmask_ir[idx] && continue
                d_ir = _radiation_step(α * nk.δ[idx], g, st)
                Eg_new, lo = _ir_update(st.E[g, k], st.E_lo[g, k], d_ir)
                st_try.E_lo[g, k] = Eg_new < underflow_guard ? 0.0 : lo
                st_try.E[g, k] = max(Eg_new, underflow_guard)
            end
        end
    end
    if remap_x && L.ns >= 2
        inc_D = L.ns >= 6
        fmask = nk.floor_mask
        @inbounds for k in 1:st.nz
            off = (k - 1) * L.neqn
            d1, d2 = _remap_simplex_pair(st.x_chem[1, k], st.x_chem[2, k],
                                         α * nk.δ[off + L.ix0 + 1], α * nk.δ[off + L.ix0 + 2],
                                         fmask[off + L.ix0 + 1], fmask[off + L.ix0 + 2];
                                         underflow_guard = underflow_guard, exp_drain = exp_drain_x)
            d3, d4 = L.ns >= 4 ? _remap_simplex_pair(st.x_chem[3, k], st.x_chem[4, k],
                                                     α * nk.δ[off + L.ix0 + 3], α * nk.δ[off + L.ix0 + 4],
                                                     fmask[off + L.ix0 + 3], fmask[off + L.ix0 + 4];
                                                     underflow_guard = underflow_guard, exp_drain = exp_drain_x) : (0.0, 0.0)
            d5, d6 = inc_D ? _remap_simplex_pair(st.x_chem[5, k], st.x_chem[6, k],
                                                 α * nk.δ[off + L.ix0 + 5], α * nk.δ[off + L.ix0 + 6],
                                                 fmask[off + L.ix0 + 5], fmask[off + L.ix0 + 6];
                                                 underflow_guard = underflow_guard, exp_drain = exp_drain_x) : (0.0, 0.0)
            sp = unpack_species_softmax(view(st.x_chem, :, k), (d1, d2, d3, d4, d5, d6), inc_D)
            st_try.x_chem[I_HP, k], st_try.x_chem[I_H2, k] = _clamp_simplex_pair(sp.xHp, sp.xH2, underflow_guard)
            if L.ns >= 4
                st_try.x_chem[I_HEP, k], st_try.x_chem[I_HEPP, k] = _clamp_simplex_pair(sp.xHep, sp.xHepp, underflow_guard)
            end
            if inc_D
                st_try.x_chem[I_DP, k], st_try.x_chem[I_HD, k] = _clamp_simplex_pair(sp.xDp, sp.xHD, underflow_guard)
            end
        end
    end
    if L.iw > 0 && cfg.convection.enabled
        @inbounds for j in 1:(st.nz + 1)
            w_min = st.w[j] > 0.0 ? 0.0 : -1.0e-11 * sc_it.s_w[j]
            st_try.w[j] < w_min && (st_try.w[j] = w_min)
        end
    end
    @inbounds for k in 1:st.nz
        (st_try.r[k + 1] > st_try.r[k] && isfinite(st_try.rho[k]) && isfinite(st_try.T[k])) || return Inf
        for g in 1:L.ng
            (st_try.E[g, k] > 0.0 && isfinite(st_try.E[g, k])) || return Inf
        end
        for s in 1:L.ns
            (st_try.x_chem[s, k] > 0.0 && isfinite(st_try.x_chem[s, k])) || return Inf
        end
        for i in 1:L.ny
            (st_try.Y_nuc[i, k] > 0.0 && isfinite(st_try.Y_nuc[i, k])) || return Inf
        end
    end
    try
        residual!(nk.R_try, δ_zero, st_try, old, sc_it, cfg, bc, L, dt, θ;
                  u_grid_prescribed, eos_nuc_pre = tpre_it)
    catch e
        e isa EOSConvergenceError && return Inf
        rethrow()
    end
    all(isfinite, nk.R_try) || return Inf
    m = 0.0
    n = nk.n
    @inbounds for i in 1:n
        s = row_mer[i]
        r_sc = w_row[i] * (s > 0.0 ? nk.R_try[i] / s : nk.R_try[i])
        m += r_sc * r_sc
    end
    return sqrt(m)
end

@noinline function _try_ynuc_trial_polish!(
    st_try::SimState, st::SimState, nk::NKWorkspace, δ_zero::Vector{Float64},
    sc_it::NewtonScales, old::OldStageData, cfg::TitanConfig, bc::BoundarySpec,
    L::EqLayout, dt::Float64, θ::Float64, α::Float64, tr_ls::Int,
    merit0::Float64, ls_thr::Float64, trace_x_weight::Float64, underflow_guard::Float64,
    u_grid_prescribed, tpre_it, row_mer::Vector{Float64},
    w_row::Vector{Float64}, ω_mer::Vector{Float64},
)
    n = nk.n
    m2_other = 0.0
    @inbounds for kb in 1:nk.nb
        r0 = (kb - 1) * L.neqn
        for eq in 1:L.neqn
            (kb <= st.nz && eq > L.iy0 && eq <= L.iy0 + L.ny) && continue
            idx = r0 + eq
            s = row_mer[idx]
            r_sc = w_row[idx] * (s > 0.0 ? nk.R_try[idx] / s : nk.R_try[idx])
            m2_other += r_sc * r_sc
        end
    end
    pol_other_thr = (tr_ls == 1 && cfg.solver.use_krylov) ?
                    min(2.0, max(20.0 * merit0, 5.0e-2)) :
                    max(3.0 * ls_thr, min(1.0e-3, 0.5 * merit0))
    if sqrt(m2_other) > pol_other_thr
        return (ran = false, ok = false, merit = Inf, st_pol = nothing, R_pol = Float64[])
    end
    st_pre_pol = copy(st_try)
    R_pre_pol  = copy(nk.R_try)
    if polish_ynuc_at_trial!(st_try, old, cfg, bc, L, dt, θ, ω_mer;
                             underflow_guard, row_mer = row_mer, trace_x_weight = trace_x_weight)
        ok_pol = try
            residual!(nk.R_try, δ_zero, st_try, old, sc_it, cfg, bc, L, dt, θ;
                      u_grid_prescribed, eos_nuc_pre = tpre_it)
            all(isfinite, nk.R_try)
        catch e
            e isa EOSConvergenceError ? false : rethrow()
        end
        if ok_pol
            m2_pol = 0.0
            @inbounds for i in 1:n
                s = row_mer[i]
                r_sc = w_row[i] * (s > 0.0 ? nk.R_try[i] / s : nk.R_try[i])
                m2_pol += r_sc * r_sc
            end
            merit_pol = sqrt(m2_pol)
            if isfinite(merit_pol) && merit_pol <= ls_thr
                @inbounds for k in 1:st.nz
                    off = (k - 1) * L.neqn
                    for yi in 1:L.ny
                        y0 = max(st.Y_nuc[yi, k], underflow_guard, 1.0e-300)
                        y1 = max(st_try.Y_nuc[yi, k], underflow_guard, 1.0e-300)
                        nk.δ[off + L.iy0 + yi] = _posmap_inv(clamp(y1 / y0, 1.0e-100, 1.0e100)) / α
                    end
                end
                return (ran = true, ok = true, merit = merit_pol, st_pol = nothing, R_pol = Float64[])
            end
            st_pol_keep::Union{Nothing,SimState} = nothing
            R_pol_keep = Float64[]
            if tr_ls <= 4 && isfinite(merit_pol) &&
               merit_pol <= min(5.0, max(400.0 * merit0, 5.0e-2))
                st_pol_keep = copy(st_try)
                R_pol_keep  = copy(nk.R_try)
            end
            copyto!(st_try, st_pre_pol)
            copyto!(nk.R_try, R_pre_pol)
            return (ran = true, ok = false, merit = merit_pol, st_pol = st_pol_keep, R_pol = R_pol_keep)
        end
    end
    copyto!(st_try, st_pre_pol)
    copyto!(nk.R_try, R_pre_pol)
    return (ran = true, ok = false, merit = Inf, st_pol = nothing, R_pol = Float64[])
end

"""
Principled Shamanskii / Multi-Step Exact-Tangent Newton-Chord Correction (Kelley 1995 §5.4):
When curved nonlinear manifolds (e.g. Ledoux convective-boundary `ΔC_mix(Δw)*ΔY` or stiff
photoionization-recombination `(E_g, x_Hp)` valleys) cause `α = 1` at `y₁` to suffer Maratos
merit rise despite exact first-order tangent descent, perform up to 4 inner Newton-chord steps
`J(y_k) δ_{k+1} ≈ -R(y_k)` using exact `jv_ad!` directional derivatives at `y_k` while reusing
the already-factorized band preconditioner `nk.penta` (`p_sck = s_band ./ s_k`), continuing
only while strict factor-of-2 contraction `m_{k+1} < 0.5 * m_k` holds and accepting immediately
once `m_{k+1} <= ls_thr`.
"""
@noinline function _try_twostep_soc!(
    st_try::SimState, st::SimState, nk::NKWorkspace, δ_zero::Vector{Float64},
    sc_it::NewtonScales, old::OldStageData, cfg::TitanConfig, bc::BoundarySpec,
    L::EqLayout, dt::Float64, θ::Float64, merit0::Float64, merit1::Float64,
    ls_thr::Float64, dmax::Float64, trace_x_weight::Float64, underflow_guard::Float64,
    u_grid_prescribed, tpre_it, row_mer::Vector{Float64}, row_jmax::Vector{Float64},
    w_row::Vector{Float64}, ω_mer::Vector{Float64},
    r_scale::Union{Nothing,Vector{Float64}},
    st_pol1::Union{Nothing,SimState}, R_pol1::Vector{Float64}, merit_pol1::Float64,
    st_pm1::Union{Nothing,SimState}, R_pm1::Vector{Float64}, merit_pm1::Float64;
    α_1::Float64 = 1.0,
)
    n = nk.n
    st_raw_bak = copy(st_try)
    R_raw_bak  = copy(nk.R_try)

    st_k = copy(st_raw_bak)
    R_k  = copy(R_raw_bak)
    m_k  = merit1
    used_pol = false
    if α_1 == 1.0 && st_pm1 !== nothing && !isempty(R_pm1) && isfinite(merit_pm1) && merit_pm1 < m_k
        copyto!(st_k, st_pm1)
        copyto!(R_k, R_pm1)
        m_k = merit_pm1
    end
    if st_pol1 !== nothing && !isempty(R_pol1) && isfinite(merit_pol1) &&
       merit_pol1 <= max(m_k, 20.0 * merit0)
        copyto!(st_k, st_pol1)
        copyto!(R_k, R_pol1)
        m_k = merit_pol1
        used_pol = true
    end
    if !isfinite(merit0) || merit0 >= 1.0e-1
        return (ok = false, iters = 0, merit = merit1, dmax_tot = dmax, dmax_qs_tot = dmax, used_pol = false)
    end
    soc_thr_max = if α_1 >= 1.0 || used_pol
        used_pol ? min(1.5, max(200.0 * merit0, 0.15)) : min(1.0, max(100.0 * merit0, 0.15))
    else
        min(0.25, max(40.0 * merit0, 5.0e-3))
    end
    if !isfinite(m_k) || m_k > soc_thr_max
        return (ok = false, iters = 0, merit = merit1, dmax_tot = dmax, dmax_qs_tot = dmax, used_pol = false)
    end

    dmax_1, _, dmax_qs_1 = _measure_step_dmax(st, nk.gdir, w_row, L, trace_x_weight, α_1, sc_it;
                                              θdt = θ * dt, fmask = nk.floor_mask,
                                              remap_x = true, exp_drain_x = false,
                                              underflow_guard = underflow_guard)
    d_tot    = isfinite(dmax_1) ? dmax_1 : (α_1 * dmax)
    d_qs_tot = isfinite(dmax_qs_1) ? dmax_qs_1 : d_tot

    has_fm    = any(nk.floor_mask)
    has_ny_pm = L.ny > 0 && st_k.nnuc == L.ny
    can_pm    = (L.ng > 0) || has_ny_pm || (L.ns >= 2)
    p_sck     = Vector{Float64}(undef, n)
    ωg_k      = Vector{Float64}(undef, n)
    δ_k       = zeros(Float64, n)
    st_best_k = copy(st_k)
    R_best_k  = similar(R_k)
    gm_it_tot = 0

    for ks in 1:4
        sc_k = compute_scales(st_k, cfg; dt = dt, rad_therm_fixed = sc_it.rad_therm)
        epre_k = precomp_nuc_eos(st_k, old, cfg, θ)
        _pack_scale_vec!(nk.s_cur, st_k, sc_k, L, nk.nb)
        @inbounds for i in 1:n
            p_sck[i] = clamp(nk.s_band[i] / max(nk.s_cur[i], 1.0e-300), 1.0e-6, 1.0e6)
        end

        norm_mer_k = 0.0
        @inbounds for i in 1:n
            if !(has_fm && nk.floor_mask[i])
                rm = ω_mer[i] * R_k[i]
                norm_mer_k += rm * rm
            end
        end
        norm_mer_k = sqrt(norm_mer_k)
        @inbounds for i in 1:n
            sj   = row_jmax[i]
            ωm_i = ω_mer[i]
            ωg_i = w_row[i] / (sj > 0.0 ? sj : 1.0)
            if ωg_i > ωm_i
                ωg_i = min(ωg_i, 100.0 * ωm_i)
                ri_a = abs(R_k[i])
                if ri_a > 0.0 && norm_mer_k > 0.0 && ωg_i * ri_a > max(ωm_i * ri_a, 2.0 * norm_mer_k)
                    ωg_i = max(ωm_i, 2.0 * norm_mer_k / ri_a)
                end
            end
            ωg_k[i] = ωg_i
        end

        fill!(δ_k, 0.0)
        ang_soc = (cfg.solver.precond_lw && L.ng >= 3) ? nk.lw_factor : nothing
        mer_tol_k = max(1.0e-4 * norm_mer_k, 0.02 * ls_thr)
        max_gm_soc = min(24, cfg.solver.gmres_max_iter)
        gres_k = _gmres_solve!(δ_k, nk, st_k, old, sc_k, cfg, bc, L, dt, θ, ωg_k;
                               angular = ang_soc,
                               row_mer = row_jmax, precond_scale = p_sck, row_precond_scale = r_scale,
                               rtol_override = 1.0e-4, ω_mer = ω_mer, mer_abs_tol = mer_tol_k,
                               u_grid_prescribed, eos_nuc_pre = epre_k,
                               rhs = R_k, maxit_override = max_gm_soc)
        gm_it_tot += gres_k.iters
        if (!gres_k.ok || gres_k.relres > 0.25) && ang_soc !== nothing
            gres_noang = _gmres_solve!(δ_k, nk, st_k, old, sc_k, cfg, bc, L, dt, θ, ωg_k;
                                       row_mer = row_jmax, precond_scale = p_sck, row_precond_scale = r_scale,
                                       rtol_override = 1.0e-4, ω_mer = ω_mer, mer_abs_tol = mer_tol_k,
                                       u_grid_prescribed, eos_nuc_pre = epre_k,
                                       rhs = R_k, maxit_override = max_gm_soc)
            gm_it_tot += gres_noang.iters
            gres_k = gres_noang
        end
        if !all(isfinite, δ_k) || !isfinite(gres_k.relres) || gres_k.relres >= 0.5
            break
        end
        if has_ny_pm
            q_uf = underflow_guard > 0.0 ? 1.01 * underflow_guard : -1.0
            @inbounds for kz in 1:st_k.nz
                off_y = (kz - 1) * L.neqn + L.iy0
                for yi in 1:L.ny
                    idx_y = off_y + yi
                    if st_k.Y_nuc[yi, kz] <= q_uf && (R_k[idx_y] >= 0.0 || δ_k[idx_y] < 0.0)
                        δ_k[idx_y] = 0.0
                    elseif w_row[idx_y] <= 1.0e-4 && abs(δ_k[idx_y]) > 2.0
                        δ_k[idx_y] = clamp(δ_k[idx_y], -2.0, 2.0)
                    end
                end
            end
        end

        α_ftb = 1.0
        if L.iw > 0 && cfg.convection.enabled && cfg.convection.fb_eps == 0.0
            @inbounds for j in 1:(st_k.nz + 1)
                idx_w = (j - 1) * L.neqn + L.iw
                if st_k.w[j] == 0.0 && R_k[idx_w] == 0.0
                    δ_k[idx_w] = 0.0
                elseif 2 <= j <= st_k.nz && st_k.w[j] > 0.0
                    dwj = sc_k.s_w[j] * δ_k[idx_w]
                    if dwj < -st_k.w[j]
                        α_ftb = min(α_ftb, st_k.w[j] / (-dwj))
                    end
                end
            end
        end
        _restrict_grid_step!(δ_k, st_k, old, cfg, bc, L)

        m_best_k   = Inf
        d2_best    = 0.0
        dqs2_best  = 0.0
        pol_best   = false

        _, dmax_exp_raw2, _ = _measure_step_dmax(st_k, δ_k, w_row, L, trace_x_weight, 1.0, sc_k;
                                                 θdt = θ * dt, fmask = nk.floor_mask,
                                                 remap_x = true, exp_drain_x = false,
                                                 underflow_guard = underflow_guard)
        α_d2 = (isfinite(dmax_exp_raw2) && dmax_exp_raw2 > 3.5) ? min(0.5, 3.0 / dmax_exp_raw2) : -1.0
        α_c1 = α_ftb < 0.95 ? (0.80 * α_ftb) : -1.0
        α_c2 = α_ftb < 0.95 ? (0.35 * α_ftb) : -1.0
        for (α_2, pm_2) in ((1.0, false), (1.0, true), (α_c1, false), (α_c2, false), (0.5, false), (α_d2, false))
            α_2 <= 0.0 && continue
            (pm_2 && !can_pm) && continue
            copyto!(nk.δ, δ_k)
            pm_used = false
            if pm_2
                @inbounds for k in 1:st_k.nz
                    off = (k - 1) * L.neqn
                    for g in 1:L.ng
                        idx = off + L.iE0 + 2 * g - 1
                        if !nk.floor_mask[idx]
                            d_old = nk.δ[idx]
                            d_new = _radiation_step(d_old, g, st_k)
                            nk.δ[idx] = d_new
                            d_new != d_old && (pm_used = true)
                        end
                    end
                    if has_ny_pm
                        for yi in 1:L.ny
                            idx = off + L.iy0 + yi
                            if !nk.floor_mask[idx]
                                d_old = nk.δ[idx]
                                d_new = _linear_to_posmap_step(d_old)
                                nk.δ[idx] = d_new
                                d_new != d_old && (pm_used = true)
                            end
                        end
                    end
                end
                L.ns >= 2 && (pm_used = true)
                !pm_used && continue
            end
            dmax_2, dmax_exp_2, dmax_qs_2 = _measure_step_dmax(st_k, nk.δ, w_row, L, trace_x_weight, α_2, sc_k;
                                                               θdt = θ * dt, fmask = nk.floor_mask,
                                                               remap_x = true, exp_drain_x = (α_2 == 1.0 && pm_used),
                                                               underflow_guard = underflow_guard)
            if !isfinite(dmax_2) || !isfinite(dmax_exp_2) || dmax_exp_2 > 4.0
                continue
            end
            m_2 = _trial_merit!(st_try, st_k, nk, δ_zero, sc_k, old, cfg, bc, L, dt, θ,
                                α_2, underflow_guard, u_grid_prescribed, tpre_it, row_mer, w_row;
                                remap_x = true, exp_drain_x = (α_2 == 1.0 && pm_used))
            did_p2 = false
            if isfinite(m_2) && m_2 > ls_thr && has_ny_pm && cfg.microphysics.include_nucnet
                m2_oth = 0.0
                @inbounds for kb in 1:nk.nb
                    r0 = (kb - 1) * L.neqn
                    for eq in 1:L.neqn
                        (kb <= st_k.nz && eq > L.iy0 && eq <= L.iy0 + L.ny) && continue
                        idx = r0 + eq
                        s = row_mer[idx]
                        r_sc = w_row[idx] * (s > 0.0 ? nk.R_try[idx] / s : nk.R_try[idx])
                        m2_oth += r_sc * r_sc
                    end
                end
                if sqrt(m2_oth) <= max(10.0 * ls_thr, 0.75 * m_k)
                    st_pre_p2 = copy(st_try)
                    R_pre_p2  = copy(nk.R_try)
                    if polish_ynuc_at_trial!(st_try, old, cfg, bc, L, dt, θ, ω_mer;
                                             underflow_guard, row_mer = row_mer, trace_x_weight = trace_x_weight)
                        ok_p2 = try
                            residual!(nk.R_try, δ_zero, st_try, old, sc_k, cfg, bc, L, dt, θ;
                                      u_grid_prescribed, eos_nuc_pre = tpre_it)
                            all(isfinite, nk.R_try)
                        catch e
                            e isa EOSConvergenceError ? false : rethrow()
                        end
                        if ok_p2
                            m2_p2 = 0.0
                            @inbounds for i in 1:n
                                s = row_mer[i]
                                r_sc = w_row[i] * (s > 0.0 ? nk.R_try[i] / s : nk.R_try[i])
                                m2_p2 += r_sc * r_sc
                            end
                            mp2 = sqrt(m2_p2)
                            if isfinite(mp2) && mp2 < m_2
                                m_2 = mp2
                                did_p2 = true
                            else
                                copyto!(st_try, st_pre_p2)
                                copyto!(nk.R_try, R_pre_p2)
                            end
                        else
                            copyto!(st_try, st_pre_p2)
                            copyto!(nk.R_try, R_pre_p2)
                        end
                    else
                        copyto!(st_try, st_pre_p2)
                        copyto!(nk.R_try, R_pre_p2)
                    end
                end
            end
            if isfinite(m_2) && m_2 <= ls_thr
                copyto!(nk.δ, nk.gdir)
                d_tot    = max(d_tot, dmax_2)
                d_qs_tot = max(d_qs_tot, dmax_qs_2)
                return (ok = true, iters = gm_it_tot, merit = m_2, dmax_tot = d_tot,
                        dmax_qs_tot = d_qs_tot, used_pol = (used_pol || did_p2))
            end
            if isfinite(m_2) && m_2 < m_best_k
                m_best_k  = m_2
                d2_best   = dmax_2
                dqs2_best = dmax_qs_2
                pol_best  = did_p2
                copyto!(st_best_k, st_try)
                copyto!(R_best_k, nk.R_try)
            end
        end

        if ks < 4 && isfinite(m_best_k) && m_best_k < 0.85 * m_k
            copyto!(st_k, st_best_k)
            copyto!(R_k, R_best_k)
            m_k       = m_best_k
            d_tot     = max(d_tot, d2_best)
            d_qs_tot  = max(d_qs_tot, dqs2_best)
            used_pol  = used_pol || pol_best
        else
            break
        end
    end

    copyto!(st_try, st_raw_bak)
    copyto!(nk.R_try, R_raw_bak)
    copyto!(nk.δ, nk.gdir)
    return (ok = false, iters = gm_it_tot, merit = merit1, dmax_tot = dmax, dmax_qs_tot = dmax, used_pol = false)
end

@noinline function _capture_wd_candidate!(
    st_wd_cand::SimState, R_wd_cand::Vector{Float64},
    st_try::SimState, R_try::Vector{Float64}, merit1::Float64,
    st_pol1::Union{Nothing,SimState}, R_pol1::Vector{Float64}, merit_pol1::Float64,
    st_pm1::Union{Nothing,SimState}, R_pm1::Vector{Float64}, merit_pm1::Float64,
    st::SimState, nk::NKWorkspace, w_row::Vector{Float64}, row_mer::Vector{Float64}, L::EqLayout,
    cfg::TitanConfig, trace_x_weight::Float64, α::Float64, sc_it::NewtonScales,
    θdt::Float64, underflow_guard::Float64,
    did_twostep_soc::Bool, dmax_soc_tot::Float64, dmax_qs_soc_tot::Float64,
)
    st_b = st_try
    R_b  = R_try
    m_b  = merit1
    used_soc = did_twostep_soc
    if !used_soc
        if st_pm1 !== nothing && !isempty(R_pm1) && isfinite(merit_pm1) && merit_pm1 < m_b
            st_b = st_pm1; R_b = R_pm1; m_b = merit_pm1
        end
        if st_pol1 !== nothing && !isempty(R_pol1) && isfinite(merit_pol1) && merit_pol1 < m_b
            st_b = st_pol1; R_b = R_pol1; m_b = merit_pol1
        end
    end
    if !isfinite(m_b)
        return (ok = false, merit = Inf, dmax = Inf, dexp = Inf, dqs = Inf)
    end
    copyto!(st_wd_cand, st_b)
    copyto!(R_wd_cand, R_b)
    if used_soc
        return (ok = true, merit = m_b, dmax = dmax_soc_tot, dexp = 0.0, dqs = dmax_qs_soc_tot)
    end
    dm_w, de_w, dq_w = _measure_step_dmax(st, nk.gdir, w_row, L, trace_x_weight, α, sc_it;
                                          θdt = θdt, fmask = nk.floor_mask,
                                          remap_x = true, exp_drain_x = false,
                                          underflow_guard = underflow_guard)
    return (ok = isfinite(dm_w) && isfinite(de_w) && de_w <= 4.5,
            merit = m_b, dmax = dm_w, dexp = de_w, dqs = dq_w)
end

@inline _w_reg(wj::Float64, swj::Float64)::UInt8 =
    wj <= 0.0 ? UInt8(0) : (wj < swj ? UInt8(1) : UInt8(2))

# Nocedal & Wright (2006, Eq. 19.9) fraction-to-the-boundary rule (τ = 0.80)
# on active convective faces above half the TDC C¹ diffusivity knee (w_j >= 0.5 w_0 = 0.05 s_w)
# paired with a waking-face trust-region bound across the quadratic D_mix(w) onset (Δw_j <= max(3 w_j, 0.25 s_w)).
@inline function _tdc_ipm_alpha_cap(α_in::Float64, st::SimState, gdir::Vector{Float64},
                                    fmask::AbstractVector{Bool}, sc::NewtonScales,
                                    L::EqLayout, cfg::TitanConfig;
                                    allow_wake_cap::Bool = false)::Float64
    (L.iw > 0 && cfg.convection.enabled && cfg.convection.fb_eps == 0.0) || return α_in
    α_w = α_in
    α_flr = min(α_in, 5.0e-3)
    @inbounds for j in 2:st.nz
        idx_w = (j - 1) * L.neqn + L.iw
        fmask[idx_w] && continue
        dwj = sc.s_w[j] * gdir[idx_w]
        w_ftb_flr = min(1.0e-4 * sc.s_w[j], 0.1)
        if st.w[j] >= w_ftb_flr && α_w * dwj < -0.80 * st.w[j]
            α_ftb = 0.80 * st.w[j] / (-dwj)
            α_w   = min(α_w, α_ftb)
            α_flr = min(α_flr, max(α_ftb, 1.0e-6))
        elseif allow_wake_cap && dwj > 0.0
            dw_cap = max(3.0 * max(st.w[j], 0.0), 0.25 * sc.s_w[j])
            if α_w * dwj > dw_cap
                α_w = min(α_w, dw_cap / dwj)
            end
        end
    end
    return max(α_w, α_flr)
end

function _fill_cross_stage_scales!(r_scale::Vector{Float64}, row_mer::Vector{Float64},
                                   row_mer_saved::Vector{Float64}, row_jmax::Vector{Float64},
                                   row_jmax_saved::Vector{Float64}, w_reg_saved::Vector{UInt8},
                                   cfg::TitanConfig, bc::BoundarySpec,
                                   L::EqLayout, nb::Int, θ_ratio::Float64)
    inv_ratio = 1.0 / θ_ratio
    nz = nb - 1
    hs = cfg.hydro.hydrostatic
    mov_mesh = cfg.mesh.mode in (:lagrangian, :prescribed)
    free_out = bc.outer_kind in (:free, :constant_p)
    fix_r_out = bc.outer_kind in (:wall, :inflow)
    @inbounds for j in 1:nb
        off = (j - 1) * L.neqn
        for eq in 1:L.neqn
            r_scale[off + eq]  = 1.0
            row_mer[off + eq]  = row_mer_saved[off + eq]
            row_jmax[off + eq] = row_jmax_saved[off + eq]
        end
        if j >= 2
            scale_ir = j <= nz ? (hs || mov_mesh) : ((hs && free_out) || (!hs && !fix_r_out && mov_mesh))
            if scale_ir
                r_scale[off + L.ir] = inv_ratio; row_mer[off + L.ir] *= θ_ratio; row_jmax[off + L.ir] *= θ_ratio
            end
            scale_iu = j <= nz || free_out
            if scale_iu
                r_scale[off + L.iu] = inv_ratio; row_mer[off + L.iu] *= θ_ratio; row_jmax[off + L.iu] *= θ_ratio
            end
        end
        if j <= nz
            r_scale[off + L.id] = inv_ratio; row_mer[off + L.id] *= θ_ratio; row_jmax[off + L.id] *= θ_ratio
            r_scale[off + L.it] = inv_ratio; row_mer[off + L.it] *= θ_ratio; row_jmax[off + L.it] *= θ_ratio
            for g in 1:L.ng
                ie = off + L.iE0 + 2 * g - 1
                r_scale[ie] = inv_ratio; row_mer[ie] *= θ_ratio; row_jmax[ie] *= θ_ratio
            end
            for s in 1:L.ns
                ix = off + L.ix0 + s
                r_scale[ix] = inv_ratio; row_mer[ix] *= θ_ratio; row_jmax[ix] *= θ_ratio
            end
            for i in 1:L.ny
                iy = off + L.iy0 + i
                r_scale[iy] = inv_ratio; row_mer[iy] *= θ_ratio; row_jmax[iy] *= θ_ratio
            end
        end
        if 2 <= j <= nz
            for g in 1:L.ng
                iF = off + L.iF0 + 2 * g
                r_scale[iF] = inv_ratio; row_mer[iF] *= θ_ratio; row_jmax[iF] *= θ_ratio
            end
            if L.iw > 0 && w_reg_saved[j] > UInt8(0)
                iw = off + L.iw
                r_scale[iw] = inv_ratio; row_mer[iw] *= θ_ratio; row_jmax[iw] *= θ_ratio
            end
        end
    end
    return nothing
end

include("ActiveSet.jl")

# The Cauchy direction has negative slope. Its Armijo target can round
# back to the old objective. Equality then gives no measured descent and
# can consume every remaining Newton iteration on a stalled fallback.
@inline function _cauchy_decreases(before,after,required_drop)
    isfinite(after) && after < before && 0.5 * after^2 <= 0.5 * before^2 - required_drop
end

function _admissible_convection(st, L, cfg, sc, tol)
    L.iw > 0 && cfg.convection.enabled || return true
    limit = max(10.0 * tol, 1.0e-8)
    return all(j -> st.w[j] >= -limit * sc.s_w[j], eachindex(st.w))
end

function _final_merit(st,L,trace_weight,rows,scale)
    weight = _row_weights(st,L,trace_weight)
    peak = 0.0
    @inbounds for i in eachindex(rows,scale,weight)
        s = scale[i]
        v = (s > 0.0 ? abs(rows[i])/s : abs(rows[i])) * weight[i]
        isfinite(v) || return Inf
        peak = max(peak,v)
    end
    peak
end

@inline _rescue_limit(tol) = max(0.5 * tol, 1.0e-10)

# A tiny steepest-descent update cannot establish Newton step convergence.
# Keep the existing two-update guard and scaled correction threshold, but
# judge the residual against the cap that actually applies to a rescue.
@inline function _cauchy_streak(previous, did_cauchy, dmax, residual, tol)
    did_cauchy && dmax < 1.0e-9 && residual > _rescue_limit(tol) ? previous + 1 : 0
end

@inline function _record_stage_contraction!(nk::NKWorkspace, converged::Bool, it::Int,
                                            d_first::Float64, d_end::Float64, α_min::Float64,
                                            ncauchy::Int, tol::Float64;
                                            d_second::Float64 = 0.0,
                                            fail_reason::Symbol = :none, fail_row::Int = 0)
    d0 = (isfinite(d_first) && d_first > 0.0) ? d_first : 0.0
    nk.last_stage_d0    = d0
    nk.last_fail_reason = fail_reason
    nk.last_fail_row    = fail_row
    if converged
        d1 = max(d0, tol)
        theta_raw = if it <= 1 || d0 <= tol
            min(0.5 * d0, 0.02)
        else
            d_fin = isfinite(d_end) ? clamp(d_end, 0.1 * tol, d1) : (0.1 * tol)
            (d_fin / d1) ^ (1.0 / (it - 1))
        end
        # Deuflhard affine-covariant contraction ratio Θ₁ = ||Δy⁽²⁾|| / ||Δy⁽¹⁾||:
        # By Newton–Kantorovich theory, genuine quadratic nonlinearity scales with initial displacement
        # Θ(Δt) ≈ (1/2) ω d₀(Δt), whereas for d₀ ≪ 0.25 (e.g. near-equilibrium ZAMS with reused-band
        # chord iterations), d_second / d₀ and (d_fin / d₀)^(1/(it-1)) reflect linear preconditioner
        # truncation rather than PDE nonlinearity. Gate empirical ratios smoothly by `s_d0 = clamp(d0 / 0.25, 0, 1)`,
        # while retaining iteration-count pressure `it > 8`, Armijo damping, and Cauchy penalties at all `d0`.
        theta_12 = (it >= 2 && isfinite(d_second) && d0 > 10.0 * tol) ?
                   clamp(d_second / d1, 0.0, 1.0) : 0.0
        s_d0     = clamp(d0 / 0.25, 0.0, 1.0)
        theta_it = it > 6 ? clamp(0.23 * Float64(it - 5) / 6.0, 0.0, 0.85) : 0.0
        s_it_al  = (ncauchy == 0 && it <= 4) ? 0.50 : ((ncauchy == 0 && it == 5) ? 0.75 : 1.0)
        theta_al = α_min < 0.25 ? (s_it_al * 0.32 * (1.0 - 4.0 * clamp(α_min, 0.0, 0.25))) : 0.0
        theta_cau = ncauchy > 0 ? (ncauchy >= 2 ? 0.55 : (0.18 + 0.37 * s_d0)) : 0.0
        nk.last_stage_theta = max(s_d0 * max(theta_raw, 0.35 * theta_12),
                                  theta_it,
                                  theta_al,
                                  theta_cau)
    else
        d1 = max(d0, tol)
        theta_f = (it >= 2 && isfinite(d_end) && d0 > 0.0) ?
                  ((max(d_end, d1) / d1) ^ (1.0 / (it - 1))) : 1.25
        nk.last_stage_theta = max(1.05, theta_f, ncauchy > 0 ? 1.35 : 1.05)
    end
    return nothing
end

mutable struct WatchdogBox
    st_wd::SimState
    st_pre_it::SimState
    st_cand::SimState
    R_cand::Vector{Float64}
    active::Bool
    steps_left::Int
    merit_ref::Float64
    trueres_ref::Float64
    n_rollbacks::Int
    has_cand::Bool
    m_cand::Float64
    α_cand::Float64
    dmax_cand::Float64
    dqs_cand::Float64
end
WatchdogBox(st::SimState, n::Int) = WatchdogBox(
    copy(st), copy(st), copy(st), zeros(Float64, n),
    false, 0, Inf, Inf, 0, false, Inf, 1.0, Inf, Inf
)

@noinline function _eval_ftb_wd_cand!(
    wd::WatchdogBox, st_try::SimState, st::SimState, nk::NKWorkspace,
    δ_zero::Vector{Float64}, sc_it::NewtonScales, old::OldStageData,
    cfg::TitanConfig, bc::BoundarySpec, L::EqLayout, dt::Float64, θ::Float64,
    dmax_exp::Float64, trace_x_weight::Float64, underflow_guard::Float64,
    u_grid_prescribed, tpre_it, row_mer::Vector{Float64}, w_row::Vector{Float64},
)
    α_base = min(1.0, 4.0 / max(dmax_exp, 4.0))
    α_wd   = _tdc_ipm_alpha_cap(α_base, st, nk.gdir, nk.floor_mask, sc_it, L, cfg; allow_wake_cap = false)
    if wd.has_cand && isapprox(α_wd, wd.α_cand; rtol = 1.0e-6)
        return true
    end
    δ_bak = copy(nk.δ)
    R_bak = copy(nk.R_try)
    copyto!(nk.δ, nk.gdir)
    m_wd = _trial_merit!(st_try, st, nk, δ_zero, sc_it, old, cfg, bc, L, dt, θ,
                         α_wd, underflow_guard, u_grid_prescribed, tpre_it, row_mer, w_row;
                         remap_x = true, exp_drain_x = false)
    dm_w, de_w, dq_w = _measure_step_dmax(st, nk.gdir, w_row, L, trace_x_weight, α_wd, sc_it;
                                          θdt = θ * dt, fmask = nk.floor_mask,
                                          remap_x = true, exp_drain_x = false,
                                          underflow_guard = underflow_guard)
    ok_wd = isfinite(m_wd) && isfinite(dm_w) && isfinite(de_w) && de_w <= 4.5
    if ok_wd && (!wd.has_cand || m_wd < wd.m_cand)
        copyto!(wd.st_cand, st_try)
        copyto!(wd.R_cand, nk.R_try)
        wd.has_cand  = true
        wd.m_cand    = m_wd
        wd.α_cand    = α_wd
        wd.dmax_cand = dm_w
        wd.dqs_cand  = dq_w
    end
    copyto!(nk.δ, δ_bak)
    copyto!(nk.R_try, R_bak)
    return wd.has_cand || ok_wd
end

@noinline function _compute_row_jmax_and_mer!(
    row_jmax::Vector{Float64}, row_mer::Vector{Float64},
    w_reg_prev::Vector{UInt8}, w_val_prev::Vector{Float64},
    nk::NKWorkspace, st::SimState, old::OldStageData, sc_it::NewtonScales,
    cfg::TitanConfig, bc::BoundarySpec, L::EqLayout, dt::Float64, θ::Float64;
    u_grid_prescribed = nothing,
    tol::Float64 = cfg.solver.newton_tol,
)
    fill!(row_jmax, 0.0)
    has_rad = L.ng > 0
    has_tdc = L.iw > 0 && cfg.convection.enabled
    E0 = nk.E[3]
    fix_r = Vector{Bool}(undef, nk.nb)
    @inbounds for cb in 1:nk.nb
        fix_r[cb] = fixed_radius(cfg, bc, cb, nk.nb) && (st.r[cb] == old.r[cb])
    end
    f_schur = if has_rad
        fs = ones(Float64, L.ng, nk.nb)
        @inbounds for cb in 1:nk.nb, g in 1:L.ng
            iF = L.iF0 + 2 * g
            dF = abs(E0[iF, iF, cb])
            if dF > 0.0
                nF = 0.0
                for o2 in -2:2
                    c2 = cb + o2
                    (1 <= c2 <= nk.nb) || continue
                    M2 = nk.E[o2 + 3]
                    fix_c2 = fix_r[c2]
                    for jc in 1:nk.neqn
                        (jc == iF || (fix_c2 && jc == L.ir)) && continue
                        a2 = abs(M2[iF, jc, cb])
                        a2 > nF && (nF = a2)
                    end
                end
                fs[g, cb] = min(1.0, nF / dF)
            end
        end
        fs
    else
        Matrix{Float64}(undef, 0, 0)
    end
    w_schur = if has_tdc
        ws = ones(Float64, nk.nb)
        @inbounds for cb in 1:nk.nb
            dW = abs(E0[L.iw, L.iw, cb])
            if dW > 0.0
                nW = 0.0
                for o2 in -2:2
                    c2 = cb + o2
                    (1 <= c2 <= nk.nb) || continue
                    M2 = nk.E[o2 + 3]
                    fix_c2 = fix_r[c2]
                    for jc in 1:nk.neqn
                        (jc == L.iw || (fix_c2 && jc == L.ir)) && continue
                        a2 = abs(M2[L.iw, jc, cb])
                        a2 > nW && (nW = a2)
                    end
                end
                ws[cb] = min(1.0, nW / dW)
            end
        end
        ws
    else
        Float64[]
    end
    u_adv_w = Vector{Float64}(undef, nk.nb)
    u_pdv_w = Vector{Float64}(undef, nk.nb)
    inv_θdt = 1.0 / max(θ * dt, 1.0e-30)
    is_lag  = cfg.mesh.mode == :lagrangian
    @inbounds for cb in 1:nk.nb
        ug_cb = if is_lag
            st.u[cb]
        elseif u_grid_prescribed !== nothing && cb <= length(u_grid_prescribed)
            Float64(u_grid_prescribed[cb])
        else
            0.0
        end
        u_turn = sc_it.s_r[cb] * inv_θdt
        su_cb  = max(sc_it.s_u[cb], 1.0e-30)
        u_adv_w[cb] = min(1.0, max(abs(st.u[cb] - ug_cb), u_turn) / su_cb)
        u_pdv_w[cb] = min(1.0, max(abs(st.u[cb]),         u_turn) / su_cb)
    end
    @inbounds for o in -2:2
        M = nk.E[o + 3]
        kb_lo = max(1, 1 - o)
        kb_hi = min(nk.nb, nk.nb - o)
        for kb in kb_lo:kb_hi
            r0 = (kb - 1) * nk.neqn
            cb = kb + o
            fix_cb = fix_r[cb]
            if kb <= st.nz
                rt_k = sc_it.rad_therm[kb]
                wa_u = u_adv_w[cb]
                we_u = max(wa_u, u_pdv_w[cb])
                ww_c = has_tdc ? w_schur[cb] : 1.0
                for j in 1:nk.neqn
                    is_fix_ir = fix_cb && (j == L.ir)
                    is_fcol = has_rad && (j > L.iF0) && (j <= L.iF0 + 2 * L.ng) && iseven(j - L.iF0)
                    w_f = is_fcol ? f_schur[(j - L.iF0) >>> 1, cb] : 1.0
                    is_ucol = (j == L.iu)
                    is_wcol = has_tdc && (j == L.iw)
                    for i in 1:nk.neqn
                        (is_fix_ir && (o != 0 || i != L.ir)) && continue
                        a = abs(M[i, j, kb])
                        is_rad_e = has_rad && (i > L.iE0) && (i <= L.iE0 + 2 * L.ng) && isodd(i - L.iE0)
                        is_erow = (i == L.it) || is_rad_e
                        is_crow = (i == L.id) ||
                                  (L.ns > 0 && i > L.ix0 && i <= L.ix0 + L.ns) ||
                                  (L.ny > 0 && i > L.iy0 && i <= L.iy0 + L.ny)
                        if is_fcol && ((rt_k && i == L.it) || is_rad_e)
                            a *= w_f
                        elseif is_ucol
                            if is_crow
                                a *= wa_u
                            elseif is_erow
                                a *= we_u
                            end
                        elseif is_wcol && (is_crow || is_erow)
                            a *= ww_c
                        end
                        row_jmax[r0 + i] = ifelse(a > row_jmax[r0 + i], a, row_jmax[r0 + i])
                    end
                end
            else
                for j in 1:nk.neqn
                    is_fix_ir = fix_cb && (j == L.ir)
                    for i in 1:nk.neqn
                        (is_fix_ir && (o != 0 || i != L.ir)) && continue
                        a = abs(M[i, j, kb])
                        row_jmax[r0 + i] = ifelse(a > row_jmax[r0 + i], a, row_jmax[r0 + i])
                    end
                end
            end
        end
    end
    # Componentwise IEEE-754 binary64 simplex-complement backward-error floor (Higham §7.1):
    # `SimState` stores ionized pair fractions `(x_a, x_b) ∈ (0, 1)²` in binary64, so when `x_a + x_b > 0.5`
    # the implicit neutral fraction `c_0 = 1 - x_a - x_b` is quantized to `eps(1.0)`, giving log-simplex
    # common-mode coordinate granularity `δ_ulp = eps(1.0) / max(c_0, SIMPLEX_COMP_WALL)` and irreducible
    # 1-ULP forward residual granularity `R_ulp[i] = Σ_{pairs} δ_ulp * |∂R_i/∂δ_a + ∂R_i/∂δ_b|`.
    if L.ns >= 2 && tol > 0.0
        inv_tol_ulp = 4.0 / max(tol, 1.0e-12)
        npairs = L.ns ÷ 2
        δ_ulp_pair = zeros(Float64, npairs, st.nz)
        has_ulp_pair = false
        @inbounds for cb in 1:st.nz
            for p in 1:npairs
                sa = 2 * p - 1
                sb = 2 * p
                xa = st.x_chem[sa, cb]
                xb = st.x_chem[sb, cb]
                if xa + xb > 0.5
                    c0 = max(1.0 - xa - xb, SIMPLEX_COMP_WALL)
                    δ_ulp_pair[p, cb] = eps(1.0) / c0
                    has_ulp_pair = true
                end
            end
        end
        if has_ulp_pair
            @inbounds for kb in 1:nk.nb
                r0 = (kb - 1) * nk.neqn
                for i in 1:nk.neqn
                    r_ulp = 0.0
                    for o in -2:2
                        cb = kb + o
                        (1 <= cb <= st.nz) || continue
                        M = nk.E[o + 3]
                        for p in 1:npairs
                            du = δ_ulp_pair[p, cb]
                            du > 0.0 || continue
                            sa = L.ix0 + 2 * p - 1
                            sb = L.ix0 + 2 * p
                            r_ulp += du * abs(M[i, sa, kb] + M[i, sb, kb])
                        end
                    end
                    s_ulp = inv_tol_ulp * r_ulp
                    if s_ulp > row_jmax[r0 + i]
                        row_jmax[r0 + i] = s_ulp
                    end
                end
            end
        end
    end
    copyto!(row_mer, row_jmax)
    if L.iw > 0 && cfg.convection.enabled
        @inbounds for j in 2:st.nz
            idx = (j - 1) * L.neqn + L.iw
            row_mer[idx] = max(row_jmax[idx], nk.Fjmax[j])
            if !isempty(w_reg_prev)
                w_reg_prev[j] = _w_reg(st.w[j], sc_it.s_w[j])
                w_val_prev[j] = st.w[j]
            end
        end
    end
    return nothing
end

@noinline function _try_shutting_tdc_resolve!(
    st::SimState, st_try::SimState, nk::NKWorkspace, δ_zero::Vector{Float64},
    sc_it::NewtonScales, old::OldStageData, cfg::TitanConfig, bc::BoundarySpec, L::EqLayout,
    dt::Float64, θ::Float64, trueres::Float64, tol::Float64, tol_override::Float64,
    merit0::Float64, merit1_acc_in::Float64, prev_polish_dmax_in::Float64,
    noise_flr::Float64, polish_flr::Float64,
    trace_x_weight::Float64, underflow_guard::Float64,
    u_grid_prescribed, eos_nuc_pre, tpre_it,
    row_mer::Vector{Float64}, row_jmax::Vector{Float64},
    w_row::Vector{Float64}, ω_mer::Vector{Float64},
    p_scale, r_scale,
    has_crumb_shut_w::Bool, st_crumb::SimState,
    R_crumb::Vector{Float64}, δ_crumb::Vector{Float64}, gdir_crumb::Vector{Float64},
    has_ny_pm::Bool,
)
    n = nk.n
    has_shut_w = false
    @inbounds for j in 2:st.nz
        idx_w = (j - 1) * L.neqn + L.iw
        if !nk.floor_mask[idx_w] && st.w[j] <= 0.0 &&
           (nk.E[3][L.iw, L.id, j] != 0.0 || nk.E[3][L.iw, L.it, j] != 0.0) &&
           nk.gdir[idx_w] < -1.0e-11
            nk.floor_mask[idx_w] = true
            has_shut_w = true
        end
    end
    gm_add = 0
    pp_dmax = prev_polish_dmax_in
    if has_shut_w
        E_bak = ntuple(o -> copy(nk.E[o]), 5)
        fm_bak = copy(nk.floor_mask_saved)
        _decouple_floor_mask_band!(nk, L)
        if factorize!(nk.penta, nk.E; warm = true, fmask = nk.floor_mask)
            copyto!(nk.floor_mask_saved, nk.floor_mask)
            ω_gmres = nk.ωg
            norm_mer2 = 0.0
            norm_gm2  = 0.0
            @inbounds for i in 1:n
                if !nk.floor_mask[i]
                    ri = nk.R0[i]
                    rm = ω_mer[i] * ri
                    rg = ω_gmres[i] * ri
                    norm_mer2 += rm * rm
                    norm_gm2  += rg * rg
                end
            end
            gm_cap = tol_override > 0.0 ? min(cfg.solver.gmres_tol, max(0.20 * tol, 1.0e-8)) : cfg.solver.gmres_tol
            rtol_gm = trueres < 1.0e-2 ? min(gm_cap, clamp(0.05 * trueres, min(5.0e-7, gm_cap), gm_cap)) : gm_cap
            rtol_mer = max(rtol_gm, trueres < 1.0e-2 ? clamp(0.05 * trueres, 5.0e-7, 1.0e-3) : 1.0e-3)
            mer_abs_t = (norm_gm2 > norm_mer2 && norm_mer2 > 0.0) ? (rtol_mer * sqrt(norm_mer2)) : 0.0
            gres = gmres_solve!(nk.δ, nk, st, old, sc_it, cfg, bc, L, dt, θ, ω_gmres;
                                row_mer = row_jmax, precond_scale = p_scale, row_precond_scale = r_scale,
                                rtol_override = rtol_gm, ω_mer = ω_mer, mer_abs_tol = mer_abs_t,
                                u_grid_prescribed, eos_nuc_pre)
            if gres.ok
                gm_add = gres.iters
                if L.iw > 0 && cfg.convection.enabled && cfg.convection.fb_eps == 0.0
                    @inbounds for j in 1:(st.nz + 1)
                        idx_w = (j - 1) * L.neqn + L.iw
                        if st.w[j] == 0.0 && nk.R0[idx_w] == 0.0 &&
                           (j == 1 || j == st.nz + 1 ||
                            (nk.E[3][L.iw, L.id, j] == 0.0 && nk.E[3][L.iw, L.it, j] == 0.0))
                            nk.δ[idx_w] = 0.0
                        end
                    end
                end
                _restrict_grid_step!(nk.δ, st, old, cfg, bc, L)
                copyto!(nk.gdir, nk.δ)
                did_pm_shut = L.ns >= 2
                if L.ng > 0 || has_ny_pm
                    @inbounds for k in 1:st.nz
                        off = (k - 1) * L.neqn
                        for g in 1:L.ng
                            idx = off + L.iE0 + 2 * g - 1
                            if !nk.floor_mask[idx]
                                d_old = nk.δ[idx]
                                d_new = _radiation_step(d_old, g, st)
                                nk.δ[idx] = d_new
                                d_new != d_old && (did_pm_shut = true)
                            end
                        end
                        if has_ny_pm
                            for yi in 1:L.ny
                                idx = off + L.iy0 + yi
                                if !nk.floor_mask[idx]
                                    d_old = nk.δ[idx]
                                    d_new = _linear_to_posmap_step(d_old)
                                    nk.δ[idx] = d_new
                                    d_new != d_old && (did_pm_shut = true)
                                end
                            end
                        end
                    end
                end
                dmax_s, dmax_exp_s = _measure_step_dmax(st, nk.δ, w_row, L, trace_x_weight, 1.0, sc_it;
                                                        θdt = θ * dt, fmask = nk.floor_mask, remap_x = true,
                                                        underflow_guard = underflow_guard)
                if isfinite(dmax_s) && isfinite(dmax_exp_s)
                    α_s = _tdc_ipm_alpha_cap(min(1.0, 4.0 / max(dmax_exp_s, 4.0)),
                                             st, nk.gdir, nk.floor_mask, sc_it, L, cfg; allow_wake_cap = false)
                    if α_s < 1.0
                        copyto!(nk.δ, nk.gdir)
                        did_pm_shut = false
                    end
                    tried_raw_s = false
                    tr_s = 1
                    α_last_s = α_s
                    merit_last_s = Inf
                    while tr_s <= 12
                        ls_thr = has_crumb_shut_w ? min((1.0 - 1e-4 * α_s) * merit0, merit1_acc_in) : ((1.0 - 1e-4 * α_s) * merit0)
                        merit1 = _trial_merit!(st_try, st, nk, δ_zero, sc_it, old, cfg, bc, L, dt, θ,
                                               α_s, underflow_guard, u_grid_prescribed, tpre_it, row_mer, w_row;
                                               remap_x = true, exp_drain_x = (α_s == 1.0 && did_pm_shut))
                        α_last_s = α_s
                        merit_last_s = merit1
                        polish_ok = !has_crumb_shut_w && (tr_s == 1) && (dmax_s < 0.5 * pp_dmax) &&
                                    ((dmax_s <= 1.0e-2 && merit0 <= polish_flr && merit1 <= 2.0 * polish_flr) ||
                                     (dmax_s <= 0.25   && merit0 <= noise_flr  && merit1 <= 2.0 * noise_flr))
                        if isfinite(merit1) && (merit1 <= ls_thr || polish_ok || (!has_crumb_shut_w && ((merit0 > noise_flr && merit1 <= noise_flr) || dmax_s <= tol)))
                            if !(merit1 <= ls_thr) && polish_ok
                                pp_dmax = dmax_s
                            end
                            dmax_acc, _, dmax_qs_acc = _measure_step_dmax(st, nk.δ, w_row, L, trace_x_weight, α_s, sc_it;
                                                                          θdt = θ * dt, fmask = nk.floor_mask,
                                                                          remap_x = true, exp_drain_x = (α_s == 1.0 && did_pm_shut),
                                                                          underflow_guard = underflow_guard)
                            copyto!(st, st_try)
                            return (accepted = true, gm_add = gm_add, α_acc = α_s, merit1_acc = merit1,
                                    dmax_acc = dmax_acc, dmax_qs_acc = dmax_qs_acc, dmax = dmax_s,
                                    α_last = α_last_s, merit_last = merit_last_s, prev_polish_dmax = pp_dmax)
                        end
                        if tr_s == 1 && did_pm_shut && !tried_raw_s
                            copyto!(nk.δ, nk.gdir)
                            did_pm_shut = false
                            tried_raw_s = true
                            continue
                        end
                        did_pm_shut && (copyto!(nk.δ, nk.gdir); did_pm_shut = false)
                        α_s *= 0.5
                        tr_s += 1
                    end
                end
            end
        end
        for o in 1:5; copyto!(nk.E[o], E_bak[o]); end
        copyto!(nk.floor_mask, fm_bak)
        copyto!(nk.floor_mask_saved, fm_bak)
        if has_crumb_shut_w
            copyto!(st, st_crumb)
            copyto!(nk.R_try, R_crumb)
            copyto!(nk.δ, δ_crumb)
            copyto!(nk.gdir, gdir_crumb)
        end
    elseif has_crumb_shut_w
        copyto!(st, st_crumb)
        copyto!(nk.R_try, R_crumb)
        copyto!(nk.δ, δ_crumb)
        copyto!(nk.gdir, gdir_crumb)
    end
    return (accepted = false, gm_add = gm_add, α_acc = 0.0, merit1_acc = Inf,
            dmax_acc = Inf, dmax_qs_acc = Inf, dmax = Inf, α_last = 0.0, merit_last = Inf,
            prev_polish_dmax = pp_dmax)
end

@noinline function _try_cauchy_fallback!(
    st::SimState, st_try::SimState, nk::NKWorkspace, δ_zero::Vector{Float64},
    sc_it::NewtonScales, old::OldStageData, cfg::TitanConfig, bc::BoundarySpec, L::EqLayout,
    dt::Float64, θ::Float64, trueres::Float64, tol::Float64, merit0::Float64,
    trace_x_weight::Float64, underflow_guard::Float64,
    u_grid_prescribed, eos_nuc_pre, tpre_it,
    row_mer::Vector{Float64}, w_row::Vector{Float64}, ω_mer::Vector{Float64},
)
    Threads.atomic_add!(NCAUCHY_TOTAL, 1)
    n = nk.n
    ωr = nk.ωr; fill!(ωr, 0.0)
    @inbounds for i in 1:n
        ωr[i] = ω_mer[i] * nk.R0[i]
    end
    gdir = nk.gdir; fill!(gdir, 0.0)
    @inbounds for kb in 1:nk.nb, o in -2:2
        cb = kb + o
        (1 <= cb <= nk.nb) || continue
        M = nk.E[o + 3]
        r0 = (kb - 1) * nk.neqn
        c0 = (cb - 1) * nk.neqn
        for i in 1:nk.neqn
            r_sc = ωr[r0 + i]
            r_sc == 0.0 && continue
            ωi = ω_mer[r0 + i]
            is_frow = L.ng > 0 && i > L.iF0 && i <= L.iF0 + 2 * L.ng && iseven(i - L.iF0)
            rm_i = row_mer[r0 + i]
            for j in 1:nk.neqn
                m_ij = M[i, j, kb]
                if is_frow && rm_i > 0.0
                    m_ij = clamp(m_ij, -rm_i, rm_i)
                end
                gdir[c0 + j] -= (ωi * m_ij) * r_sc
            end
        end
    end
    if any(nk.floor_mask)
        @inbounds for i in 1:n
            nk.floor_mask[i] && (gdir[i] = 0.0)
        end
    end
    if L.iw > 0 && cfg.convection.enabled && cfg.convection.fb_eps == 0.0
        @inbounds for j in 1:(st.nz + 1)
            idx_w = (j - 1) * L.neqn + L.iw
            if st.w[j] <= 0.0 && nk.R0[idx_w] >= 0.0 &&
               (j == 1 || j == st.nz + 1 ||
                (nk.E[3][L.iw, L.id, j] == 0.0 && nk.E[3][L.iw, L.it, j] == 0.0))
                gdir[idx_w] = 0.0
            end
        end
    end
    _restrict_grid_step!(gdir, st, old, cfg, bc, L)
    Jg = nk.Jg; fill!(Jg, 0.0)
    fast_cauchy = cfg.radiation.closure === :m1 && cfg.solver.precond_first_order_lresp && trueres > max(10.0 * tol, 1.0e-5)
    jv_ad!(Jg, gdir, st, old, sc_it, cfg, bc, L, dt, θ;
           u_grid_prescribed, eos_nuc_pre, lresp_mode = fast_cauchy ? 1 : 3, freeze_nonlocal = fast_cauchy, nk)
    slope = 0.0
    curv = 0.0
    @inbounds for i in 1:n
        jg_sc = ω_mer[i] * Jg[i]
        slope += ωr[i] * jg_sc
        curv  += jg_sc * jg_sc
    end
    dmax_c = Inf
    if slope < 0.0 && curv > 0.0 && isfinite(slope) && isfinite(curv)
        tc = -slope / curv
        @. nk.δ = tc * gdir
        dmax_c, _ = _measure_step_dmax(st, nk.δ, w_row, L, trace_x_weight, 1.0, sc_it)
        α = 1.0
        for _ in 1:12
            merit1 = _trial_merit!(st_try, st, nk, δ_zero, sc_it, old, cfg, bc, L, dt, θ,
                                   α, underflow_guard, u_grid_prescribed, tpre_it, row_mer, w_row)
            if _cauchy_decreases(merit0, merit1, -1e-4 * α * tc * slope)
                dmax_acc, _ = _measure_step_dmax(st, nk.δ, w_row, L, trace_x_weight, α, sc_it)
                copyto!(st, st_try)
                return (accepted = true, α_acc = α, merit1_acc = merit1, dmax_acc = dmax_acc, dmax = dmax_c)
            end
            α *= 0.5
        end
    end
    return (accepted = false, α_acc = 0.0, merit1_acc = Inf, dmax_acc = Inf, dmax = dmax_c)
end

@noinline function newton_solve!(st::SimState, old::OldStageData, nk::NKWorkspace,
                             cfg::TitanConfig, bc::BoundarySpec, L::EqLayout,
                             dt::Float64, θ::Float64;
                             u_grid_prescribed = nothing,
                             trace_x_weight::Float64 = 1e-8,
                             underflow_guard::Float64 = 1e-250,
                             allow_cross_stage_reuse::Bool = false,
                             tol_override::Float64 = 0.0,
                             angular_response::Union{Nothing,AngularResponse} = nothing)
    nk.step_check = nothing
    nk.bleach_fold_detected = false
    cfg.microphysics.include_h2_ali && st.nh2lev > 0 && old.lines === nothing &&
        throw(ArgumentError("Newton requires the coupled H₂ radiation field"))
    tol    = tol_override > 0.0 ? tol_override : cfg.solver.newton_tol
    maxit  = cfg.solver.newton_max_iter
    n      = nk.n
    δ_zero = zeros(Float64, n)
    if underflow_guard > 0.0 && L.ns >= 4
        inc_D_0 = L.ns >= 6
        @inbounds for k in 1:st.nz
            st.x_chem[I_HP, k],  st.x_chem[I_H2, k]   = _clamp_simplex_pair(st.x_chem[I_HP, k],  st.x_chem[I_H2, k],   underflow_guard)
            st.x_chem[I_HEP, k], st.x_chem[I_HEPP, k] = _clamp_simplex_pair(st.x_chem[I_HEP, k], st.x_chem[I_HEPP, k], underflow_guard)
            if inc_D_0
                st.x_chem[I_DP, k], st.x_chem[I_HD, k] = _clamp_simplex_pair(st.x_chem[I_DP, k], st.x_chem[I_HD, k], underflow_guard)
            end
        end
    end
    st_try = copy(st)
    wd     = WatchdogBox(st, n)

    dmax    = Inf
    trueres = Inf
    ncauchy = 0
    n_stag_cauchy = 0
    n_stag_fold = 0
    n_crease_releases = 0
    n_upwind_releases = 0
    n_gs_lifts = 0
    nk.n_band_assem = 0
    nk.n_band_reuse = 0
    nk.used_cross_stage_step = false
    warm_pre::Any = nothing
    trial_pre_cur::Union{Nothing,LRespCache} = let p0 = precomp_nuc_eos(st, old, cfg, θ)
        p0 isa LRespCache ? p0 : nothing
    end
    use_lcache = trial_pre_cur !== nothing

    have_band           = false
    cross_stage_band    = false
    did_wake_lift       = false
    n_bleach_lifts      = 0
    last_bleach_lift_it = -10
    bleach_lifted_mask  = zeros(UInt8, st.nz)
    n_ledoux_lifts      = 0
    ledoux_lifted_mask  = (L.iw > 0 && cfg.convection.enabled) ? falses(st.nz + 1) : BitVector()
    act_tdc_mask        = (L.iw > 0 && cfg.convection.enabled) ? falses(st.nz + 1) : BitVector()
    w_prev_it           = (L.iw > 0 && cfg.convection.enabled) ? copy(st.w) : Float64[]
    reuse_cnt         = 0
    n_soc_fails       = 0
    force_reassemble  = true
    prev_alpha        = 0.0
    prev_ls_ratio     = 1.0
    prev_prev_dmax    = Inf
    prev_dmax         = Inf
    prev_prev_dmax_qs = Inf
    prev_dmax_qs      = Inf
    prev_polish_dmax  = Inf
    prev_merit_ratio  = 1.0
    prev_merit1       = Inf
    best_merit        = Inf
    best_merit_it     = 1
    merit_it3         = Inf
    merit_ref_it      = 3
    prev_gmres_iters  = 999
    d_first_stage     = 0.0
    d_second_stage    = 0.0
    α_min_stage       = 1.0
    worst_row         = 0
    row_jmax          = zeros(Float64, n)
    row_mer           = zeros(Float64, n)
    w_reg_prev        = (L.iw > 0 && cfg.convection.enabled) ? zeros(UInt8, st.nz + 1) : UInt8[]
    w_val_prev        = (L.iw > 0 && cfg.convection.enabled) ? zeros(Float64, st.nz + 1) : Float64[]
    has_heavy_eos     = (cfg.microphysics.eos != :ideal) || (L.ns > 0) || (L.ny > 0)

    # Bank et al. (1985) TR-BDF2 Stage-1 -> Stage-2 band reuse (`θ₁ γ dt == θ₂ C₂ dt`).
    # Require `rad_therm` at `(st, dt)` to match `nk.rad_therm_saved` so a Stage-1 -> Stage-2
    # `dt` change (`γ dt` vs `C₂ dt`) never solves with a stale combined/separate row split
    # that disagrees with `H2Coupling._line_snapshot` / `ThermalClosure._correct_thermal_groups!`.
    sc_init = compute_scales(st, cfg; dt = dt)
    rad_therm_solve::Union{Nothing,Vector{Bool}} = nothing
    if allow_cross_stage_reuse && cfg.solver.use_krylov && has_heavy_eos &&
       cfg.solver.precond_reuse_max > 0 && nk.have_saved_band && nk.saved_theta > 0.0 &&
       isapprox(nk.saved_theta_dt, θ * dt; rtol = 1.0e-6) &&
       nk.rad_therm_saved == sc_init.rad_therm
        _fill_cross_stage_scales!(nk.r_scale, row_mer, nk.row_mer_saved, row_jmax, nk.row_jmax_saved,
                                  nk.w_reg_saved, cfg, bc, L, nk.nb, θ / nk.saved_theta)
        if L.iw > 0 && cfg.convection.enabled
            copyto!(w_reg_prev, nk.w_reg_saved)
            copyto!(w_val_prev, nk.w_val_saved)
        end
        rad_therm_solve  = copy(nk.rad_therm_saved)
        have_band        = true
        cross_stage_band = !isapprox(θ, nk.saved_theta; rtol = 1.0e-12)
        force_reassemble = false
        prev_alpha       = 1.0
        prev_dmax        = 0.0
        prev_dmax_qs     = 0.0
        prev_merit_ratio = 0.0
        prev_gmres_iters = 1
    end

    sc_prev::Union{Nothing,NewtonScales} = nothing
    maxit_eff = maxit
    it = 0
    while it < maxit_eff
        it += 1
        if it > 1 && n_gs_lifts < 6 && _lift_gs_depletion_rws!(st, old, cfg, L, θ, underflow_guard)
            n_gs_lifts += 1
            force_reassemble = true
            warm_pre = nothing
            if use_lcache
                trial_pre_cur = LRespCache(st.nz)
            end
        end
        sc_it = if it == 1
            rad_therm_solve = copy(sc_init.rad_therm)
            sc_init
        else
            cs_reuse = (sc_prev !== nothing && prev_dmax_qs <= 0.05) ? sc_prev.cs : nothing
            compute_scales(st, cfg; dt = dt, rad_therm_fixed = rad_therm_solve, cs_cached = cs_reuse)
        end
        sc_prev = sc_it
        eos_nuc_pre = (use_lcache && warm_pre !== nothing) ? warm_pre : precomp_nuc_eos(st, old, cfg, θ)
        tpre_it = trial_pre_cur
        w_row = _row_weights(st, L, trace_x_weight)   # frozen across trueres, dmax, merit0 and merit1

        fb_switched = false
        if have_band && L.iw > 0 && cfg.convection.enabled
            @inbounds for j in 2:st.nz
                if _w_reg(st.w[j], sc_it.s_w[j]) != w_reg_prev[j] ||
                   (cfg.convection.fb_eps == 0.0 && st.w[j] <= 0.0 && it > 1 &&
                    nk.E[3][L.iw, L.id, j] == 0.0 && nk.R_try[(j - 1) * L.neqn + L.iw] != 0.0)
                    fb_switched = true
                    break
                end
            end
        end

        try_reuse = cfg.solver.use_krylov &&
                    has_heavy_eos &&
                    cfg.solver.precond_reuse_max > 0 &&
                    have_band &&
                    (!cross_stage_band || it == 1) &&
                    !force_reassemble &&
                    !fb_switched &&
                    reuse_cnt < cfg.solver.precond_reuse_max &&
                    prev_alpha == 1.0 &&
                    prev_dmax_qs <= 0.15 &&
                    prev_dmax <= 0.60 &&
                    (prev_dmax_qs <= tol || prev_dmax_qs <= 0.40 * prev_prev_dmax_qs || prev_dmax <= 0.40 * prev_prev_dmax) &&
                    (prev_merit_ratio <= 0.30 || prev_merit1 <= max(1.0e-4 * tol, 1.0e-12)) &&
                    prev_gmres_iters <= (cfg.solver.h2_precond_reuse ? 24 : 12)

        accepted        = false
        did_cauchy      = false
        did_crease      = false
        did_ynuc_polish = false
        did_twostep_soc = false
        did_wd_step     = false
        did_bleach_it   = false
        dmax_acc        = Inf
        dmax_qs_acc     = Inf
        α_acc       = 0.0
        α_init_it   = 1.0
        merit0     = 0.0
        merit1_acc = Inf
        gmres_it   = 1

        for attempt in 1:2
            used_reuse = (attempt == 1) && try_reuse
            p_scale::Union{Nothing,Vector{Float64}} = nothing
            r_scale::Union{Nothing,Vector{Float64}} = nothing
            if !used_reuse
                assemble_band!(nk, st, old, sc_it, cfg, bc, L, dt, θ;
                               u_grid_prescribed, eos_nuc_pre, precond_only = cfg.solver.use_krylov)
                nk.n_band_assem += 1
                if !all(isfinite, nk.R0)
                    nk.have_saved_band = false
                    _record_stage_contraction!(nk, false, it, d_first_stage, Inf, α_min_stage, ncauchy, tol;
                                               fail_reason = :nonfinite_r0, fail_row = worst_row)
                    return (converged = false, niters = it, dmax = Inf, trueres = Inf, ncauchy = ncauchy)
                end
                if it == 1 && !did_wake_lift &&
                   _lift_waking_floor_guesses!(st, old, nk, L, dt, underflow_guard;
                                               fresh_band = true, spherical = is_spherical(cfg.mesh))
                    did_wake_lift = true
                    sc_it = compute_scales(st, cfg; dt = dt, rad_therm_fixed = rad_therm_solve, cs_cached = sc_it.cs)
                    sc_prev = sc_it
                    eos_nuc_pre = precomp_nuc_eos(st, old, cfg, θ)
                    if use_lcache && eos_nuc_pre isa LRespCache
                        trial_pre_cur = eos_nuc_pre
                        tpre_it = trial_pre_cur
                    end
                    w_row = _row_weights(st, L, trace_x_weight)
                    assemble_band!(nk, st, old, sc_it, cfg, bc, L, dt, θ;
                                   u_grid_prescribed, eos_nuc_pre, precond_only = cfg.solver.use_krylov)
                    nk.n_band_assem += 1
                    if !all(isfinite, nk.R0)
                        nk.have_saved_band = false
                        return (converged = false, niters = it, dmax = Inf, trueres = Inf, ncauchy = ncauchy)
                    end
                end

                # Row Jacobian max-norm max_c |J_b[r, c]| (column-major SIMD sweep, before preconditioner regularization).
                # - Flux columns `iF` on radiation/total-thermal energy rows (`iE_g`, and `L.it` when `sc_it.rad_therm[kb]`)
                #   are weighted by their local radiation-momentum Schur factor `min(1, max_{c≠iF}|J[iF,c]| / |J[iF,iF]|)`
                #   so free-streaming flux scales `A_j * s_F` cannot dilute `row_jmax[iE_g]` or `row_jmax[L.it]`.
                # - Velocity columns `L.iu` (`s_u = max(|u|, c_s)`) on zone conservation & energy rows (`L.id`, `L.ix`, `L.iy`,
                #   `L.it`, `L.iE_g`) are weighted by `min(1, max(|u_adv|, s_r/(θ dt)) / s_u)` so subsonic quasi-hydrostatic
                #   steps (`c_s θ dt / Δr >> 1`, `|u| << c_s`) measure conservation in physical mass/energy turnover `dm/dt`
                #   rather than artificial `c_s θ dt / Δr ~ 10⁵–10⁶` acoustic Courant multiples (`w_u == 1` whenever
                #   `|u| >= c_s` or `c_s θ dt <= s_r`).
                # - TDC velocity columns `L.iw` on zone conservation & energy rows are weighted by their local FB Schur factor
                #   `min(1, max_{c≠iw}|J[iw,c]| / |J[iw,iw]|)` (`0` on locked inactive `(1, 0)` faces, `1` on active faces).
                _compute_row_jmax_and_mer!(row_jmax, row_mer, w_reg_prev, w_val_prev,
                                           nk, st, old, sc_it, cfg, bc, L, dt, θ; u_grid_prescribed, tol)
                has_rad = L.ng > 0

                if cfg.solver.use_krylov && has_rad
                    _regularize_inward_rtie_precond!(nk, st, L)
                end
                ok_lu = factorize!(nk.penta, nk.E)
                if !ok_lu
                    nk.have_saved_band = false
                    _record_stage_contraction!(nk, false, it, d_first_stage, Inf, α_min_stage, ncauchy, tol;
                                               fail_reason = :lu_fail, fail_row = worst_row)
                    return (converged = false, niters = it, dmax = Inf, trueres = Inf, ncauchy = ncauchy)
                end
                tr_assem = 0.0
                @inbounds for idx in 1:n
                    s = row_mer[idx]
                    v = (s > 0.0 ? abs(nk.R0[idx]) / s : abs(nk.R0[idx])) * w_row[idx]
                    v > tr_assem && (tr_assem = v)
                end
                fb_eps_arg = (L.iw > 0 && cfg.convection.enabled) ? cfg.convection.fb_eps : -1.0
                ang_grp = (cfg.solver.precond_lw && L.ng >= 3) ? 3 :
                          ((it == 1 && !did_wake_lift && angular_response !== nothing) ? angular_response.group : 0)
                did_floor_proj = _apply_active_floor_projection!(nk, st, L, underflow_guard;
                                                                 extended_isotopes = cfg.solver.isotope_projection === :extended,
                                                                 fb_eps = fb_eps_arg, old = old,
                                                                 w_row = w_row, row_mer = row_mer,
                                                                 tol = tol, trueres = tr_assem,
                                                                 spherical = is_spherical(cfg.mesh),
                                                                 angular_group = ang_grp)
                if did_floor_proj
                    ok_lu = isfinite(nk.penta.minpiv) && nk.penta.minpiv > 0.0
                    if !ok_lu
                        nk.have_saved_band = false
                        _record_stage_contraction!(nk, false, it, d_first_stage, Inf, α_min_stage, ncauchy, tol;
                                                   fail_reason = :floor_lu_fail, fail_row = worst_row)
                        return (converged = false, niters = it, dmax = Inf, trueres = Inf, ncauchy = ncauchy)
                    end
                end
                _pack_scale_vec!(nk.s_band, st, sc_it, L, nk.nb)
                copyto!(nk.row_mer_saved, row_mer)
                copyto!(nk.row_jmax_saved, row_jmax)
                copyto!(nk.floor_mask_saved, nk.floor_mask)
                copyto!(nk.rad_therm_saved, sc_it.rad_therm)
                if L.iw > 0 && cfg.convection.enabled
                    copyto!(nk.w_reg_saved, w_reg_prev)
                    copyto!(nk.w_val_saved, w_val_prev)
                end
                nk.have_saved_band = true
                nk.saved_theta_dt  = θ * dt
                nk.saved_theta     = θ
                have_band          = true
                cross_stage_band   = false
                reuse_cnt          = 0
            else
                copyto!(nk.floor_mask, nk.floor_mask_saved)
                if !cross_stage_band
                    copyto!(row_mer, nk.row_mer_saved)
                    copyto!(row_jmax, nk.row_jmax_saved)
                end
                if it == 1
                    try
                        residual!(nk.R0, δ_zero, st, old, sc_it, cfg, bc, L, dt, θ;
                                  u_grid_prescribed, eos_nuc_pre)
                    catch e
                        if e isa EOSConvergenceError
                            continue
                        end
                        rethrow()
                    end
                    all(isfinite, nk.R0) || continue
                    if L.iw > 0 && cfg.convection.enabled && cfg.convection.fb_eps == 0.0
                        fb_wake_bad = false
                        @inbounds for j in 2:st.nz
                            idx_w = (j - 1) * L.neqn + L.iw
                            if (nk.floor_mask[idx_w] || (nk.E[3][L.iw, L.id, j] == 0.0 && nk.E[3][L.iw, L.it, j] == 0.0)) &&
                               st.w[j] <= 0.0 && nk.R0[idx_w] < -1.0e-9 * sc_it.s_w[j]
                                fb_wake_bad = true
                                break
                            end
                        end
                        fb_wake_bad && continue
                    end
                    if !did_wake_lift &&
                       _lift_waking_floor_guesses!(st, old, nk, L, dt, underflow_guard;
                                                   fresh_band = false, spherical = is_spherical(cfg.mesh))
                        continue
                    end
                else
                    # `nk.R_try` from the accepted step at the end of `it - 1` is already the exact R(st, δ = 0)
                    copyto!(nk.R0, nk.R_try)
                end
                _pack_scale_vec!(nk.s_cur, st, sc_it, L, nk.nb)
                scale_drift_bad = false
                @inbounds for i in 1:n
                    ratio_i = nk.s_band[i] / nk.s_cur[i]
                    if !nk.floor_mask[i] && w_row[i] > 1.0e-4 && (ratio_i < 1.0e-3 || ratio_i > 1.0e3)
                        scale_drift_bad = true
                        break
                    end
                    nk.p_scale[i] = clamp(ratio_i, 1.0e-6, 1.0e6)
                end
                scale_drift_bad && continue
                p_scale = nk.p_scale
                if cross_stage_band
                    r_scale = nk.r_scale
                end
            end

            trueres = 0.0
            worst_row = 0
            @inbounds for idx in 1:n
                s = row_mer[idx]
                v = (s > 0.0 ? abs(nk.R0[idx]) / s : abs(nk.R0[idx])) * w_row[idx]
                if v > trueres
                    trueres = v
                    worst_row = idx
                end
            end

            ω_mer = nk.ωm
            @inbounds for i in 1:n
                s = row_mer[i]
                ω_mer[i] = w_row[i] / (s > 0.0 ? s : 1.0)
            end

            # Linear solve for Newton step δ (Eisenstat-Walker schedule: loose far from root, continuous across tol).
            # GMRES uses `ω_gmres[i] = w_row[i] / row_jmax[i]` (keeping exact `w_row` Wien-tail/trace weights while
            # preventing `Fjmax / row_jmax ~ 10⁶` dilution on subsonic convective `L.iw` rows so `δ_w` converges cleanly!).
            if cfg.solver.use_krylov
                is_polish_gm = tol_override > 0.0 && tol_override < cfg.solver.newton_tol
                gm_base = is_polish_gm ? min(cfg.solver.gmres_tol, clamp(50.0 * tol, 1.0e-8, cfg.solver.gmres_tol)) : cfg.solver.gmres_tol
                gm_flr  = is_polish_gm ? min(5.0e-7, gm_base) : (used_reuse ? 5.0e-6 : 5.0e-7)
                rtol_gm = if trueres < 1.0e-2
                    min(gm_base, clamp(0.05 * trueres, gm_flr, gm_base))
                else
                    used_reuse ? min(gm_base, 5.0e-4) : gm_base
                end
                rtol_mer = max(rtol_gm, trueres < 1.0e-2 ? clamp(0.05 * trueres, min(1.0e-6, gm_flr), 1.0e-3) : (used_reuse ? 5.0e-4 : 1.0e-3))
                # Primal-Dual Active Set (Hintermüller, Ito & Kunisch 2002) for active convective interfaces:
                # When `Fjmax >> s_w` (by `10⁹×` on long thermal/nuclear steps), any tiny thermal overshoot
                # `0 < F_tdc[j] <= 1e-4 Fjmax[j]` on an active convective face (`w_j > 0`) makes `(1 - w/r) s_w >> s_w |∂F/∂w|`,
                # rotating unscaled `fb_smooth(w, F_tdc, 0)` onto the `w = 0` tangent (`Δw < 0`) instead of taking the
                # `10⁻⁹` thermal adjustment `F_tdc + DF·δ = 0`. Linearize all `0 < F_tdc <= 1e-4 Fjmax` active faces
                # on `F_tdc + DF·δ = 0` (dropping back to FB on any face where `w + Δw <= 0`), while evaluating Armijo
                # and convergence on the 100% unmodified `fb_smooth` residual.
                !isempty(act_tdc_mask) && fill!(act_tdc_mask, false)
                has_act_tdc = false
                if !used_reuse && L.iw > 0 && cfg.convection.enabled && cfg.convection.fb_eps == 0.0
                    @inbounds for j in 2:st.nz
                        idx_w = (j - 1) * L.neqn + L.iw
                        if !nk.floor_mask[idx_w] &&
                           st.w[j] > 0.0 &&
                           nk.EF_tdc[3][L.iw, j] >= 0.0 &&
                           nk.Fjmax[j] > 0.0 &&
                           abs(nk.F0_tdc[j]) <= 1.0e-3 * nk.Fjmax[j]
                            act_tdc_mask[j] = true
                            has_act_tdc = true
                        end
                    end
                end
                E_iw_bak  = has_act_tdc ? ntuple(m -> copy(view(nk.E[m], L.iw, :, :)), 5) : nothing
                rj_iw_bak = has_act_tdc ? Float64[row_jmax[(j - 1) * L.neqn + L.iw] for j in 1:nk.nb] : Float64[]
                rhs_gm    = has_act_tdc ? copy(nk.R0) : nk.R0
                if has_act_tdc && E_iw_bak !== nothing
                    @inbounds for j in 2:st.nz
                        act_tdc_mask[j] || continue
                        idx_w = (j - 1) * L.neqn + L.iw
                        rhs_gm[idx_w]   = nk.F0_tdc[j]
                        row_jmax[idx_w] = max(rj_iw_bak[j], nk.Fjmax[j])
                        for o in -2:2
                            cb = j + o
                            (1 <= cb <= nk.nb) || continue
                            c0 = (cb - 1) * L.neqn
                            for col in 1:L.neqn
                                nk.E[o + 3][L.iw, col, j] = nk.floor_mask[c0 + col] ? 0.0 : nk.EF_tdc[o + 3][col, j]
                            end
                        end
                    end
                    if !factorize!(nk.penta, nk.E)
                        fill!(act_tdc_mask, false)
                        has_act_tdc = false
                        for m in 1:5; copyto!(view(nk.E[m], L.iw, :, :), E_iw_bak[m]); end
                        @inbounds for j in 1:nk.nb; row_jmax[(j - 1) * L.neqn + L.iw] = rj_iw_bak[j]; end
                        copyto!(rhs_gm, nk.R0)
                        factorize!(nk.penta, nk.E)
                    end
                end
                ω_gmres = nk.ωg
                has_fm_r = any(nk.floor_mask)
                norm_mer2 = 0.0
                @inbounds for i in 1:n
                    if !(has_fm_r && nk.floor_mask[i])
                        rm = ω_mer[i] * rhs_gm[i]
                        norm_mer2 += rm * rm
                    end
                end
                norm_mer = sqrt(norm_mer2)
                norm_gm2 = 0.0
                @inbounds for i in 1:n
                    sj   = row_jmax[i]
                    ωm_i = ω_mer[i]
                    ωg_i = w_row[i] / (sj > 0.0 ? sj : 1.0)
                    if ωg_i > ωm_i
                        ωg_i = min(ωg_i, 100.0 * ωm_i)
                        ri_a = abs(rhs_gm[i])
                        if ri_a > 0.0 && norm_mer > 0.0 && ωg_i * ri_a > max(ωm_i * ri_a, 2.0 * norm_mer)
                            ωg_i = max(ωm_i, 2.0 * norm_mer / ri_a)
                        end
                    end
                    ω_gmres[i] = ωg_i
                    if !(has_fm_r && nk.floor_mask[i])
                        rg = ωg_i * rhs_gm[i]
                        norm_gm2 += rg * rg
                    end
                end
                mer_abs_t = (norm_gm2 > norm_mer2 && norm_mer2 > 0.0) ? (rtol_mer * sqrt(norm_mer2)) : 0.0
                # An optional derivative belongs to the incoming candidate.
                # A lifted state, reused band or later iterate invalidates it.
                response = it == 1 && !used_reuse && !did_wake_lift ? angular_response : nothing
                reuse_limit = used_reuse ? (cross_stage_band ? 14 : (it == 1 ? (cfg.solver.h2_precond_reuse ? 28 : 14) : typemax(Int))) : typemax(Int)
                gres = gmres_solve!(nk.δ, nk, st, old, sc_it, cfg, bc, L, dt, θ, ω_gmres;
                                    reuse_limit,
                                    row_mer = row_jmax, precond_scale = p_scale, row_precond_scale = r_scale,
                                    rtol_override = rtol_gm, ω_mer = ω_mer, mer_abs_tol = mer_abs_t,
                                    angular_response = response,
                                    u_grid_prescribed, eos_nuc_pre,
                                    rhs = rhs_gm, act_tdc_mask = has_act_tdc ? act_tdc_mask : nothing)
                if has_act_tdc && E_iw_bak !== nothing
                    dropped_act = false
                    if !gres.ok
                        fill!(act_tdc_mask, false)
                        dropped_act = true
                    else
                        @inbounds for j in 2:st.nz
                            if act_tdc_mask[j] && (st.w[j] + sc_it.s_w[j] * nk.δ[(j - 1) * L.neqn + L.iw] <= 0.0)
                                act_tdc_mask[j] = false
                                dropped_act = true
                            end
                        end
                    end
                    if dropped_act
                        has_act_tdc = any(act_tdc_mask)
                        for m in 1:5; copyto!(view(nk.E[m], L.iw, :, :), E_iw_bak[m]); end
                        @inbounds for j in 1:nk.nb; row_jmax[(j - 1) * L.neqn + L.iw] = rj_iw_bak[j]; end
                        copyto!(rhs_gm, nk.R0)
                        if has_act_tdc
                            @inbounds for j in 2:st.nz
                                act_tdc_mask[j] || continue
                                idx_w = (j - 1) * L.neqn + L.iw
                                rhs_gm[idx_w]   = nk.F0_tdc[j]
                                row_jmax[idx_w] = max(rj_iw_bak[j], nk.Fjmax[j])
                                for o in -2:2
                                    cb = j + o
                                    (1 <= cb <= nk.nb) || continue
                                    c0 = (cb - 1) * L.neqn
                                    for col in 1:L.neqn
                                        nk.E[o + 3][L.iw, col, j] = nk.floor_mask[c0 + col] ? 0.0 : nk.EF_tdc[o + 3][col, j]
                                    end
                                end
                            end
                        end
                        factorize!(nk.penta, nk.E)
                        norm_mer2 = 0.0
                        @inbounds for i in 1:n
                            if !(has_fm_r && nk.floor_mask[i])
                                rm = ω_mer[i] * rhs_gm[i]
                                norm_mer2 += rm * rm
                            end
                        end
                        norm_mer = sqrt(norm_mer2)
                        norm_gm2 = 0.0
                        @inbounds for i in 1:n
                            sj   = row_jmax[i]
                            ωm_i = ω_mer[i]
                            ωg_i = w_row[i] / (sj > 0.0 ? sj : 1.0)
                            if ωg_i > ωm_i
                                ωg_i = min(ωg_i, 100.0 * ωm_i)
                                ri_a = abs(rhs_gm[i])
                                if ri_a > 0.0 && norm_mer > 0.0 && ωg_i * ri_a > max(ωm_i * ri_a, 2.0 * norm_mer)
                                    ωg_i = max(ωm_i, 2.0 * norm_mer / ri_a)
                                end
                            end
                            ω_gmres[i] = ωg_i
                            if !(has_fm_r && nk.floor_mask[i])
                                rg = ωg_i * rhs_gm[i]
                                norm_gm2 += rg * rg
                            end
                        end
                        mer_abs_t = (norm_gm2 > norm_mer2 && norm_mer2 > 0.0) ? (rtol_mer * sqrt(norm_mer2)) : 0.0
                        gres2 = gmres_solve!(nk.δ, nk, st, old, sc_it, cfg, bc, L, dt, θ, ω_gmres;
                                             reuse_limit,
                                             row_mer = row_jmax, precond_scale = p_scale, row_precond_scale = r_scale,
                                             rtol_override = rtol_gm, ω_mer = ω_mer, mer_abs_tol = mer_abs_t,
                                             angular_response = response,
                                             u_grid_prescribed, eos_nuc_pre,
                                             rhs = rhs_gm, act_tdc_mask = has_act_tdc ? act_tdc_mask : nothing)
                        gres = (; gres2..., iters = gres.iters + gres2.iters)
                    end
                end
                if !gres.ok
                    if E_iw_bak !== nothing
                        for m in 1:5; copyto!(view(nk.E[m], L.iw, :, :), E_iw_bak[m]); end
                        @inbounds for j in 1:nk.nb; row_jmax[(j - 1) * L.neqn + L.iw] = rj_iw_bak[j]; end
                        nk.have_saved_band = false
                        have_band = false
                    end
                    used_reuse && continue
                    _record_stage_contraction!(nk, false, it, d_first_stage, Inf, α_min_stage, ncauchy, tol;
                                               fail_reason = :gmres_fail, fail_row = worst_row)
                    return (converged = false, niters = it, dmax = Inf, trueres = trueres, ncauchy = ncauchy)
                end
                ang_grp_aug = (cfg.solver.precond_lw && L.ng >= 3) ? 3 : (response !== nothing ? response.group : 0)
                if _augment_active_floor_mask!(nk, st, L, underflow_guard;
                                               extended_isotopes = cfg.solver.isotope_projection === :extended,
                                               old = old, w_row = w_row, row_mer = row_mer,
                                               tol = tol, trueres = trueres,
                                               spherical = is_spherical(cfg.mesh),
                                               angular_group = ang_grp_aug)
                    used_reuse && continue
                    _decouple_floor_mask_band!(nk, L)
                    ok_lu = factorize!(nk.penta, nk.E; warm = true, fmask = nk.floor_mask)
                    if !ok_lu
                        if E_iw_bak !== nothing
                            for m in 1:5; copyto!(view(nk.E[m], L.iw, :, :), E_iw_bak[m]); end
                            @inbounds for j in 1:nk.nb; row_jmax[(j - 1) * L.neqn + L.iw] = rj_iw_bak[j]; end
                        end
                        nk.have_saved_band = false
                        _record_stage_contraction!(nk, false, it, d_first_stage, Inf, α_min_stage, ncauchy, tol;
                                                   fail_reason = :aug_lu_fail, fail_row = worst_row)
                        return (converged = false, niters = it, dmax = Inf, trueres = trueres, ncauchy = ncauchy)
                    end
                    copyto!(nk.floor_mask_saved, nk.floor_mask)
                    norm_mer2 = 0.0
                    norm_gm2  = 0.0
                    @inbounds for i in 1:n
                        if !nk.floor_mask[i]
                            ri = rhs_gm[i]
                            rm = ω_mer[i] * ri
                            rg = ω_gmres[i] * ri
                            norm_mer2 += rm * rm
                            norm_gm2  += rg * rg
                        end
                    end
                    mer_abs_t = (norm_gm2 > norm_mer2 && norm_mer2 > 0.0) ? (rtol_mer * sqrt(norm_mer2)) : 0.0
                    gres = gmres_solve!(nk.δ, nk, st, old, sc_it, cfg, bc, L, dt, θ, ω_gmres;
                                        row_mer = row_jmax, precond_scale = p_scale, row_precond_scale = r_scale,
                                        rtol_override = rtol_gm, ω_mer = ω_mer, mer_abs_tol = mer_abs_t,
                                        u_grid_prescribed, eos_nuc_pre,
                                        rhs = rhs_gm, act_tdc_mask = has_act_tdc ? act_tdc_mask : nothing)
                    if !gres.ok
                        if E_iw_bak !== nothing
                            for m in 1:5; copyto!(view(nk.E[m], L.iw, :, :), E_iw_bak[m]); end
                            @inbounds for j in 1:nk.nb; row_jmax[(j - 1) * L.neqn + L.iw] = rj_iw_bak[j]; end
                            nk.have_saved_band = false
                        end
                        _record_stage_contraction!(nk, false, it, d_first_stage, Inf, α_min_stage, ncauchy, tol;
                                                   fail_reason = :aug_gmres_fail, fail_row = worst_row)
                        return (converged = false, niters = it, dmax = Inf, trueres = trueres, ncauchy = ncauchy)
                    end
                end
                if E_iw_bak !== nothing
                    for m in 1:5; copyto!(view(nk.E[m], L.iw, :, :), E_iw_bak[m]); end
                    @inbounds for j in 1:nk.nb; row_jmax[(j - 1) * L.neqn + L.iw] = rj_iw_bak[j]; end
                    if has_act_tdc
                        nk.have_saved_band = false
                        have_band = false
                    end
                end
                if used_reuse && (gres.relres > rtol_gm || !gres.mer_ok || gres.iters > reuse_limit)
                    continue
                end
                gmres_it = gres.iters
            else
                has_fm = any(nk.floor_mask)
                @inbounds for i in 1:n
                    nk.w[i] = (has_fm && nk.floor_mask[i]) ? 0.0 : -nk.R0[i]
                end
                solve!(nk.δ, nk.penta, nk.w)
                if has_fm
                    @inbounds for i in 1:n
                        nk.floor_mask[i] && (nk.δ[i] = 0.0)
                    end
                end
                if !all(isfinite, nk.δ)
                    _record_stage_contraction!(nk, false, it, d_first_stage, Inf, α_min_stage, ncauchy, tol;
                                               fail_reason = :nonfinite_delta, fail_row = worst_row)
                    return (converged = false, niters = it, dmax = Inf, trueres = trueres, ncauchy = ncauchy)
                end
                gmres_it = 1
            end

            if L.iw > 0 && cfg.convection.enabled && cfg.convection.fb_eps == 0.0
                @inbounds for j in 1:(st.nz + 1)
                    idx_w = (j - 1) * L.neqn + L.iw
                    if st.w[j] == 0.0 && nk.R0[idx_w] == 0.0 &&
                       (j == 1 || j == st.nz + 1 ||
                        (!used_reuse && nk.E[3][L.iw, L.id, j] == 0.0 && nk.E[3][L.iw, L.it, j] == 0.0) ||
                        (used_reuse && w_reg_prev[j] == UInt8(0)))
                        nk.δ[idx_w] = 0.0
                    end
                end
            end

            _restrict_grid_step!(nk.δ, st, old, cfg, bc, L)
            # Save raw linear step in `nk.gdir` (unused until any Cauchy fallback after line search): if the first
            # 3 `_linear_to_posmap_step` trials reject (e.g. when `δ_raw ∈ (-9, -0.9)` maps to `δ_pm ≈ -9000` and
            # distorts small-α slopes), trials `4..12` fall back to `posmap(α * δ_raw)` with exact tangent `δ_raw`.
            copyto!(nk.gdir, nk.δ)
            has_ny_pm = L.ny > 0 && st.nnuc == L.ny
            did_pm_remap = L.ns >= 2
            if L.ng > 0 || has_ny_pm
                @inbounds for k in 1:st.nz
                    off = (k - 1) * L.neqn
                    for g in 1:L.ng
                        idx = off + L.iE0 + 2 * g - 1
                        if !nk.floor_mask[idx]
                            d_old = nk.δ[idx]
                            d_new = _radiation_step(d_old, g, st)
                            nk.δ[idx] = d_new
                            d_new != d_old && (did_pm_remap = true)
                        end
                    end
                    if has_ny_pm
                        for yi in 1:L.ny
                            idx = off + L.iy0 + yi
                            if !nk.floor_mask[idx]
                                d_old = nk.δ[idx]
                                d_new = _linear_to_posmap_step(d_old)
                                nk.δ[idx] = d_new
                                d_new != d_old && (did_pm_remap = true)
                            end
                        end
                    end
                end
            end

            dmax, dmax_exp = _measure_step_dmax(st, nk.δ, w_row, L, trace_x_weight, 1.0, sc_it;
                                                θdt = θ * dt, fmask = nk.floor_mask, remap_x = true,
                                                underflow_guard = underflow_guard)
            if !isfinite(dmax) || !isfinite(dmax_exp)
                used_reuse && continue
                _record_stage_contraction!(nk, false, it, d_first_stage, Inf, α_min_stage, ncauchy, tol;
                                           fail_reason = :nonfinite_dmax, fail_row = worst_row)
                return (converged = false, niters = it, dmax = Inf, trueres = trueres, ncauchy = ncauchy)
            end
            if used_reuse
                max_raw_reuse = 0.0
                @inbounds for i in 1:n
                    if !nk.floor_mask[i]
                        ai = w_row[i] > 1.0e-4 ? max(w_row[i] * abs(nk.δ[i]), 0.1 * abs(nk.δ[i])) :
                             (nk.δ[i] > 0.0 ? (1.0e3 * w_row[i] * abs(nk.δ[i])) : (w_row[i] * abs(nk.δ[i])))
                        ai > max_raw_reuse && (max_raw_reuse = ai)
                    end
                end
                if max_raw_reuse > 2.0
                    continue
                end
            end

            merit0 = 0.0
            @inbounds for i in 1:n
                s = row_mer[i]
                r_sc = w_row[i] * (s > 0.0 ? nk.R0[i] / s : nk.R0[i])
                merit0 += r_sc * r_sc
            end
            merit0 = sqrt(merit0)
            if !used_reuse
                copyto!(wd.st_pre_it, st)
                if wd.active && (merit0 <= (1.0 - 1.0e-4) * wd.merit_ref || trueres <= min(0.25 * tol, 0.5 * wd.trueres_ref))
                    wd.active = false
                    wd.steps_left = 0
                end
                is_polish_pre = tol_override > 0.0 && tol_override < cfg.solver.newton_tol
                if it >= 2 && !wd.active && !is_polish_pre && n_ledoux_lifts < 5 && trueres > tol &&
                   L.iw > 0 && cfg.convection.enabled
                    lifted_conv = (L.ny == NNUC_NS && cfg.microphysics.include_nucnet &&
                                   _lift_ledoux_conv_fold!(st_try, st, old, nk, sc_it, cfg, bc, L, dt, θ,
                                                           underflow_guard, trace_x_weight, δ_zero, u_grid_prescribed, tpre_it,
                                                           row_mer, w_row, ω_mer, merit0, w_prev_it, ledoux_lifted_mask, true)) ||
                                  _lift_tdc_schur_fold!(st_try, st, old, nk, sc_it, cfg, bc, L, dt, θ,
                                                        underflow_guard, trace_x_weight, δ_zero, u_grid_prescribed, tpre_it,
                                                        row_mer, w_row, ω_mer, merit0, w_prev_it, ledoux_lifted_mask, true)
                    if lifted_conv
                        copyto!(st, st_try)
                        !isempty(w_prev_it) && copyto!(w_prev_it, st.w)
                        n_ledoux_lifts += 1
                        maxit_eff       = max(maxit_eff, min(it + 12, maxit + 8))
                        did_bleach_it   = true
                        accepted        = true
                        break
                    end
                end
            end

            α = _tdc_ipm_alpha_cap(min(1.0, 4.0 / max(dmax_exp, 4.0)),
                                   st, nk.gdir, nk.floor_mask, sc_it, L, cfg; allow_wake_cap = false)
            α_init_it = α
            if used_reuse && α < 1.0
                continue
            end
            if α < 1.0
                copyto!(nk.δ, nk.gdir)
                did_pm_remap = false
            end
            n_ls = used_reuse ? 1 : 12
            noise_flr  = max(1.0e-4 * tol, 1.0e-12 * max(1.0, merit0))
            polish_flr = max(2.50 * tol, 1.0e-10)
            α_last = α
            merit_last = Inf
            max_g = dmax_exp
            if !used_reuse
                @inbounds for kb in 1:nk.nb
                    off_g = (kb - 1) * L.neqn
                    for eq_g in 1:L.neqn
                        i = off_g + eq_g
                        if !nk.floor_mask[i]
                            if kb <= st.nz && L.ix0 < eq_g <= L.ix0 + L.ns
                                ag = abs(nk.gdir[i])
                            else
                                ag = w_row[i] * abs(nk.gdir[i])
                            end
                            ag > max_g && (max_g = ag)
                        end
                    end
                end
            end
            if it == 1
                d_first_stage = max(d_first_stage, dmax_exp)
                nk.last_init_dmax = max(nk.last_init_dmax, dmax_exp)
            end
            n_ls_tot = if used_reuse
                n_ls
            elseif merit0 <= noise_flr && max_g <= 1.5 && prev_alpha < 0.125
                6
            elseif max_g > 1.5 || merit0 < 1.0e-2
                18
            else
                n_ls
            end
            tried_raw_alpha1 = false
            n_ynuc_pol = 0
            tried_soc = false
            merit_pm1 = Inf
            st_pm1::Union{Nothing,SimState} = nothing
            R_pm1 = Float64[]
            merit_pol1 = Inf
            st_pol1::Union{Nothing,SimState} = nothing
            R_pol1 = Float64[]
            dmax_soc_tot = Inf
            dmax_qs_soc_tot = Inf
            wd.has_cand = false
            tr_ls = 1
            has_crumb_shut_w = false
            st_crumb = st_try
            R_crumb = Float64[]
            δ_crumb = Float64[]
            gdir_crumb = Float64[]
            has_cr_cand = false
            α_cr_cand = 0.0
            merit_cr_cand = Inf
            exp_cr_cand = false
            st_cr_cand::Union{Nothing,SimState} = nothing
            R_cr_cand = Float64[]
            δ_cr_cand = Float64[]
            while tr_ls <= n_ls_tot
                if tr_ls == 13
                    α_tay = 2.0 / max_g
                    if isfinite(merit_last) && α_last > 0.0 && merit_last > merit0 * (1.0 - α_last)
                        denom_q = merit_last - merit0 * (1.0 - α_last)
                        if denom_q > 0.0
                            α_quad = 0.5 * (α_last * α_last) * merit0 / denom_q
                            if 0.0 < α_quad < α
                                α_tay = min(α_tay, max(α_quad, 1.0e-9 * α_init_it))
                            end
                        end
                    end
                    if α_tay < α
                        α = α_tay
                    elseif merit0 >= 1.0e-2
                        break
                    end
                end
                ls_thr = used_reuse ? (0.5 * merit0) : ((1.0 - 1e-4 * α) * merit0)
                merit1 = _trial_merit!(st_try, st, nk, δ_zero, sc_it, old, cfg, bc, L, dt, θ,
                                       α, underflow_guard, u_grid_prescribed, tpre_it, row_mer, w_row;
                                       remap_x = true, exp_drain_x = (α == 1.0 && did_pm_remap))
                α_last = α
                merit_last = merit1
                polish_ok = (tr_ls == 1) && (dmax < 0.5 * prev_polish_dmax) &&
                            ((dmax <= 1.0e-2 && ((merit0 <= polish_flr && merit1 <= 2.0 * polish_flr) ||
                              (trueres <= max(0.5 * tol, 1.0e-10) && merit1 <= 2.0 * max(polish_flr, merit0) &&
                               _final_merit(st_try, L, trace_x_weight, nk.R_try, row_mer) <= max(tol, 2.0 * trueres)))) ||
                             (dmax <= 0.25   && merit0 <= noise_flr  && merit1 <= 2.0 * noise_flr))
                st_pol_cur::Union{Nothing,SimState} = nothing
                R_pol_cur  = Float64[]
                merit_pol_cur = Inf
                if !used_reuse && tr_ls <= 10 && n_ynuc_pol < 3 && (!did_pm_remap || tried_raw_alpha1) &&
                   !(isfinite(merit1) && (merit1 <= ls_thr || polish_ok || (merit0 > noise_flr && merit1 <= noise_flr) || dmax <= tol)) &&
                   isfinite(merit1) && has_ny_pm && cfg.microphysics.include_nucnet && α > 0.0
                    pol_res = _try_ynuc_trial_polish!(st_try, st, nk, δ_zero, sc_it, old, cfg, bc, L, dt, θ,
                                                      α, tr_ls, merit0, ls_thr, trace_x_weight, underflow_guard,
                                                      u_grid_prescribed, tpre_it, row_mer, w_row, ω_mer)
                    if pol_res.ran
                        n_ynuc_pol += 1
                        if pol_res.ok
                            merit1 = pol_res.merit
                            merit_last = pol_res.merit
                            did_ynuc_polish = true
                        elseif pol_res.st_pol !== nothing
                            merit_pol_cur = pol_res.merit
                            st_pol_cur    = pol_res.st_pol
                            R_pol_cur     = pol_res.R_pol
                            if tr_ls == 1
                                merit_pol1 = pol_res.merit
                                st_pol1    = pol_res.st_pol
                                R_pol1     = pol_res.R_pol
                            end
                        end
                    end
                end
                if !used_reuse && cfg.solver.use_krylov && !tried_soc && n_soc_fails < 2 && tr_ls <= 12 &&
                   (!did_pm_remap || tried_raw_alpha1) &&
                   !(isfinite(merit1) && (merit1 <= ls_thr || polish_ok || (merit0 > noise_flr && merit1 <= noise_flr) || dmax <= tol))
                    soc_res = _try_twostep_soc!(st_try, st, nk, δ_zero, sc_it, old, cfg, bc, L, dt, θ,
                                                merit0, merit1, ls_thr, dmax, trace_x_weight, underflow_guard,
                                                u_grid_prescribed, tpre_it, row_mer, row_jmax, w_row, ω_mer, r_scale,
                                                st_pol_cur, R_pol_cur, merit_pol_cur, st_pm1, R_pm1, merit_pm1;
                                                α_1 = α)
                    if soc_res.iters > 0
                        tried_soc = true
                        !soc_res.ok && (n_soc_fails += 1)
                    end
                    gmres_it += soc_res.iters
                    if soc_res.ok
                        merit1          = soc_res.merit
                        merit_last      = soc_res.merit
                        dmax            = soc_res.dmax_tot
                        dmax_soc_tot    = soc_res.dmax_tot
                        dmax_qs_soc_tot = soc_res.dmax_qs_tot
                        did_twostep_soc = true
                        did_pm_remap    = false
                        soc_res.used_pol && (did_ynuc_polish = true)
                    end
                end
                if !used_reuse && cfg.solver.use_krylov && tr_ls == 1 && (!did_pm_remap || tried_raw_alpha1)
                    wdc = _capture_wd_candidate!(wd.st_cand, wd.R_cand, st_try, nk.R_try, merit1,
                                                 st_pol1, R_pol1, merit_pol1, st_pm1, R_pm1, merit_pm1,
                                                 st, nk, w_row, row_mer, L, cfg, trace_x_weight, α, sc_it,
                                                 θ * dt, underflow_guard,
                                                 did_twostep_soc, dmax_soc_tot, dmax_qs_soc_tot)
                    if wdc.ok
                        wd.has_cand  = true
                        wd.m_cand    = wdc.merit
                        wd.α_cand    = α
                        wd.dmax_cand = wdc.dmax
                        wd.dqs_cand  = wdc.dqs
                    end
                end
                reuse_root_ok = used_reuse && !cross_stage_band && cfg.solver.h2_precond_reuse &&
                                dmax <= tol && merit1 <= max(merit0, polish_flr) &&
                                _final_merit(st_try, L, trace_x_weight, nk.R_try, row_mer) <= max(0.25 * tol, 1.0e-12)
                if isfinite(merit1) && (merit1 <= ls_thr || reuse_root_ok || (!used_reuse && (polish_ok || (merit0 > noise_flr && merit1 <= noise_flr) || dmax <= tol)))
                    if !used_reuse && !(merit1 <= ls_thr) && polish_ok
                        prev_polish_dmax = dmax
                    end
                    if did_twostep_soc
                        dmax_acc    = dmax_soc_tot
                        dmax_qs_acc = dmax_qs_soc_tot
                    else
                        dmax_acc, _, dmax_qs_acc = _measure_step_dmax(st, nk.δ, w_row, L, trace_x_weight, α, sc_it;
                                                                      θdt = θ * dt, fmask = nk.floor_mask,
                                                                      remap_x = true, exp_drain_x = (α == 1.0 && did_pm_remap),
                                                                      underflow_guard = underflow_guard)
                    end
                    if !did_twostep_soc && !used_reuse && α < 0.125 && cfg.solver.use_krylov && L.iw > 0 &&
                       cfg.convection.enabled && cfg.convection.fb_eps == 0.0
                        @inbounds for j in 2:st.nz
                            idx_w = (j - 1) * L.neqn + L.iw
                            if !nk.floor_mask[idx_w] && st.w[j] <= 0.0 &&
                               (nk.E[3][L.iw, L.id, j] != 0.0 || nk.E[3][L.iw, L.it, j] != 0.0) &&
                               nk.gdir[idx_w] < -1.0e-11
                                has_crumb_shut_w = true
                                break
                            end
                        end
                    end
                    if has_crumb_shut_w
                        st_crumb = copy(st_try)
                        R_crumb = copy(nk.R_try)
                        δ_crumb = copy(nk.δ)
                        gdir_crumb = copy(nk.gdir)
                    else
                        copyto!(st, st_try)
                    end
                    accepted = true
                    α_acc = α
                    merit1_acc = merit1
                    if used_reuse
                        reuse_cnt += 1
                        nk.n_band_reuse += 1
                        if cross_stage_band && it == 1
                            nk.used_cross_stage_step = true
                        end
                    end
                    break
                end
                if !has_cr_cand && !used_reuse && L.iw > 0 && cfg.convection.enabled &&
                   cfg.convection.fb_eps == 0.0 && n_crease_releases < 4 &&
                   α >= 0.125 * α_init_it && (!did_pm_remap || tried_raw_alpha1) &&
                   isfinite(merit1) && merit1 <= max(4.0 * merit0, 1.0e-3)
                    n_cr_c = 0
                    m2_nocr_c = 0.0
                    @inbounds for kb in 1:nk.nb
                        r0 = (kb - 1) * nk.neqn
                        idx_w = r0 + L.iw
                        rm_w = max(row_mer[idx_w], 1.0e-300)
                        is_cr_w = (2 <= kb <= st.nz) && (st.w[kb] <= 0.0) &&
                                  (row_jmax[idx_w] <= 1.0e-4 * nk.Fjmax[kb]) &&
                                  (w_row[idx_w] * abs(nk.R0[idx_w]) <= 1.0e-8 * rm_w) &&
                                  (nk.R_try[idx_w] < -1.0e-7 * rm_w)
                        is_cr_w && (n_cr_c += 1)
                        for eq in 1:nk.neqn
                            (is_cr_w && eq == L.iw) && continue
                            idx = r0 + eq
                            s = row_mer[idx]
                            r_sc = w_row[idx] * (s > 0.0 ? nk.R_try[idx] / s : nk.R_try[idx])
                            m2_nocr_c += r_sc * r_sc
                        end
                    end
                    if n_cr_c > 0 && sqrt(m2_nocr_c) <= (1.0 - 1.0e-4 * α) * merit0
                        has_cr_cand   = true
                        α_cr_cand     = α
                        merit_cr_cand = merit1
                        exp_cr_cand   = (α == 1.0 && did_pm_remap)
                        st_cr_cand    = copy(st_try)
                        R_cr_cand     = copy(nk.R_try)
                        δ_cr_cand     = copy(nk.δ)
                    end
                end
                if tr_ls == 1 && !used_reuse && did_pm_remap && !tried_raw_alpha1
                    if isfinite(merit1) && merit1 <= min(0.5, max(100.0 * merit0, 5.0e-2))
                        merit_pm1 = merit1
                        st_pm1    = copy(st_try)
                        R_pm1     = copy(nk.R_try)
                    end
                    copyto!(nk.δ, nk.gdir)
                    did_pm_remap = false
                    tried_raw_alpha1 = true
                    continue
                end
                did_pm_remap && (copyto!(nk.δ, nk.gdir); did_pm_remap = false)
                α *= 0.5
                tr_ls += 1
            end
            # Active-set feasible tangent re-solve for shutting-off `fb_eps == 0` TDC interfaces (`st.w <= 0` receiving
            # `δ_w < 0` on `(1, 2)` branch, where `_trial_merit!` clamping `w >= w_min` invalidates `∂D_if/∂w * δ_w` and
            # `∂F_tdc/∂w * δ_w`): runs ONLY if the unconstrained step rejected Armijo or was crushed to a tiny crumb
            # `α_acc < 0.125` on a fresh band, so waking faces (`gdir > 0`) are never gagged!
            if (!accepted || has_crumb_shut_w) && !used_reuse && cfg.solver.use_krylov && L.iw > 0 &&
               cfg.convection.enabled && cfg.convection.fb_eps == 0.0
                sres = _try_shutting_tdc_resolve!(st, st_try, nk, δ_zero, sc_it, old, cfg, bc, L,
                                                  dt, θ, trueres, tol, tol_override, merit0, merit1_acc, prev_polish_dmax,
                                                  noise_flr, polish_flr, trace_x_weight, underflow_guard,
                                                  u_grid_prescribed, eos_nuc_pre, tpre_it,
                                                  row_mer, row_jmax, w_row, ω_mer, p_scale, r_scale,
                                                  has_crumb_shut_w, st_crumb, R_crumb, δ_crumb, gdir_crumb,
                                                  has_ny_pm)
                gmres_it += sres.gm_add
                prev_polish_dmax = sres.prev_polish_dmax
                if sres.accepted
                    accepted    = true
                    α_acc       = sres.α_acc
                    merit1_acc  = sres.merit1_acc
                    dmax_acc    = sres.dmax_acc
                    dmax_qs_acc = sres.dmax_qs_acc
                    dmax        = sres.dmax
                    if !has_crumb_shut_w
                        α_last     = sres.α_last
                        merit_last = sres.merit_last
                    end
                end
            end
            # Semismooth active-set FB release (`fb_eps == 0`): when an inactive `(w <= 0, F >= 0)` interface locked on
            # generalized Jacobian `(1, 0)` (`δ_w ≈ 0`) crosses `F = 0` into `F_try < 0` along a genuine descent step on
            # all non-crease rows (including when backtracking otherwise crushed `α_acc < 0.125 α_init` to stay on `F > 0`
            # and Zeno-stall before the crease), accept the crease-crossing step and reassemble so `it + 1` unlocks `(1, 2)`.
            if has_cr_cand && st_cr_cand !== nothing && (!accepted || α_acc < 0.125 * α_init_it) &&
               !used_reuse && n_crease_releases < 4 && α_cr_cand > (accepted ? α_acc : 0.0)
                copyto!(nk.δ, δ_cr_cand)
                copyto!(nk.R_try, R_cr_cand)
                dmax_acc, _, dmax_qs_acc = _measure_step_dmax(st, nk.δ, w_row, L, trace_x_weight, α_cr_cand, sc_it;
                                                              θdt = θ * dt, fmask = nk.floor_mask, remap_x = true,
                                                              exp_drain_x = exp_cr_cand, underflow_guard = underflow_guard)
                copyto!(st, st_cr_cand)
                accepted = true
                did_crease = true
                n_crease_releases += 1
                α_acc = α_cr_cand
                merit1_acc = merit_cr_cand
            elseif !accepted && !used_reuse && L.iw > 0 && cfg.convection.enabled &&
               cfg.convection.fb_eps == 0.0 && n_crease_releases < 4 && isfinite(merit_last)
                n_cr = 0
                m2_nocr = 0.0
                @inbounds for kb in 1:nk.nb
                    r0 = (kb - 1) * nk.neqn
                    idx_w = r0 + L.iw
                    rm_w = max(row_mer[idx_w], 1.0e-300)
                    is_cr_w = (2 <= kb <= st.nz) && (st.w[kb] <= 0.0) &&
                              (row_jmax[idx_w] <= 1.0e-4 * nk.Fjmax[kb]) &&
                              (w_row[idx_w] * abs(nk.R0[idx_w]) <= 1.0e-8 * rm_w) &&
                              (nk.R_try[idx_w] < -1.0e-6 * rm_w)
                    is_cr_w && (n_cr += 1)
                    for eq in 1:nk.neqn
                        (is_cr_w && eq == L.iw) && continue
                        idx = r0 + eq
                        s = row_mer[idx]
                        r_sc = w_row[idx] * (s > 0.0 ? nk.R_try[idx] / s : nk.R_try[idx])
                        m2_nocr += r_sc * r_sc
                    end
                end
                if n_cr > 0 && sqrt(m2_nocr) <= (1.0 - 1.0e-4 * α_last) * merit0 &&
                   merit_last <= max(4.0 * merit0, 1.0e-3)
                    dmax_acc, _, dmax_qs_acc = _measure_step_dmax(st, nk.δ, w_row, L, trace_x_weight, α_last, sc_it;
                                                                  θdt = θ * dt, fmask = nk.floor_mask, remap_x = true,
                                                                  exp_drain_x = false, underflow_guard = underflow_guard)
                    copyto!(st, st_try)
                    accepted = true
                    did_crease = true
                    n_crease_releases += 1
                    α_acc = α_last
                    merit1_acc = merit_last
                end
            end
            # Eulerian upwind donor-reversal crease release (`ur[j] = 0`): when an interior face `j` crosses
            # `uθ[j] = 0` (`uθ_0[j] * uθ_try[j] < 0`, switching upwind donor across a shock/ionization front
            # where `row_mer` was scaled on the pre-reversal donor) while all non-reversal zones descend cleanly,
            # step just across `uθ[j] = 0` and reassemble at `it + 1` on the post-reversal upwind branch.
            if !accepted && !used_reuse && cfg.mesh.mode == :eulerian && u_grid_prescribed === nothing &&
               n_upwind_releases < 4 && trueres > tol
                α_ucr = Inf
                rev_z = falses(st.nz)
                @inbounds for j in 2:st.nz
                    uθ0_j = θ * st.u[j] + (1.0 - θ) * old.u[j]
                    duθ_j = θ * sc_it.s_u[j] * nk.gdir[(j - 1) * L.neqn + L.iu]
                    if isfinite(duθ_j) && abs(duθ_j) > 1.0e-30 && uθ0_j * (uθ0_j + α_init_it * duθ_j) < 0.0
                        α_j = -uθ0_j / duθ_j
                        if 0.0 < α_j < α_init_it
                            rev_z[j - 1] = true
                            rev_z[j]     = true
                            α_j < α_ucr && (α_ucr = α_j)
                        end
                    end
                end
                if isfinite(α_ucr) && α_ucr < 0.5 * α_init_it
                    α_u = min(α_init_it, max(1.5 * α_ucr, 1.0e-4))
                    copyto!(nk.δ, nk.gdir)
                    m_u = _trial_merit!(st_try, st, nk, δ_zero, sc_it, old, cfg, bc, L, dt, θ,
                                        α_u, underflow_guard, u_grid_prescribed, tpre_it, row_mer, w_row;
                                        remap_x = true, exp_drain_x = false)
                    if isfinite(m_u)
                        m2_norev = 0.0
                        @inbounds for kb in 1:nk.nb
                            (kb <= st.nz && rev_z[kb]) && continue
                            r0 = (kb - 1) * nk.neqn
                            for eq in 1:nk.neqn
                                idx = r0 + eq
                                s = row_mer[idx]
                                r_sc = w_row[idx] * (s > 0.0 ? nk.R_try[idx] / s : nk.R_try[idx])
                                m2_norev += r_sc * r_sc
                            end
                        end
                        if sqrt(m2_norev) <= (1.0 - 1.0e-4 * α_u) * merit0
                            dmax_acc, _, dmax_qs_acc = _measure_step_dmax(st, nk.δ, w_row, L, trace_x_weight, α_u, sc_it;
                                                                          θdt = θ * dt, fmask = nk.floor_mask, remap_x = true,
                                                                          exp_drain_x = false, underflow_guard = underflow_guard)
                            copyto!(st, st_try)
                            accepted          = true
                            did_crease        = true
                            n_upwind_releases += 1
                            α_acc             = α_u
                            merit1_acc        = m_u
                        end
                    end
                end
            end
            # If Armijo rejected a reused-band step, immediately retry iteration `it` with a fresh band!
            if used_reuse
                if accepted
                    break
                end
                continue
            end
            is_polish_ls = tol_override > 0.0 && tol_override < cfg.solver.newton_tol
            α_ls_cur = α_acc / max(α_init_it, 1.0e-30)
            if it >= 2 && !wd.active && !is_polish_ls && n_ledoux_lifts < 5 && trueres > tol &&
               (!accepted || (min(α_acc, α_ls_cur) <= 0.125 && merit1_acc > 0.90 * merit0)) &&
               L.iw > 0 && cfg.convection.enabled
                lifted_conv_ls = (L.ny == NNUC_NS && cfg.microphysics.include_nucnet &&
                                  _lift_ledoux_conv_fold!(st_try, wd.st_pre_it, old, nk, sc_it, cfg, bc, L, dt, θ,
                                                          underflow_guard, trace_x_weight, δ_zero, u_grid_prescribed, tpre_it,
                                                          row_mer, w_row, ω_mer, merit0, w_prev_it, ledoux_lifted_mask, false)) ||
                                 _lift_tdc_schur_fold!(st_try, wd.st_pre_it, old, nk, sc_it, cfg, bc, L, dt, θ,
                                                       underflow_guard, trace_x_weight, δ_zero, u_grid_prescribed, tpre_it,
                                                       row_mer, w_row, ω_mer, merit0, w_prev_it, ledoux_lifted_mask, false)
                if lifted_conv_ls
                    copyto!(st, st_try)
                    !isempty(w_prev_it) && copyto!(w_prev_it, st.w)
                    n_ledoux_lifts += 1
                    maxit_eff       = max(maxit_eff, min(it + 12, maxit + 8))
                    did_bleach_it   = true
                    accepted        = true
                    break
                end
            end
            if !accepted && n_bleach_lifts < 5 && it >= last_bleach_lift_it + 2 && !wd.active && it >= 2 && !is_polish_ls && trueres > tol
                if _lift_bleaching_ifront_guess!(st, old, nk, cfg, L, dt, θ, underflow_guard;
                                                 sc_it, bc, δ_zero, u_grid_prescribed, row_mer, w_row, merit0, bleach_lifted_mask)
                    n_bleach_lifts     += 1
                    last_bleach_lift_it = it
                    n_bleach_lifts >= 2 && (maxit_eff = min(maxit + 6 * (n_bleach_lifts - 1), maxit + 18))
                    did_bleach_it       = true
                    accepted            = true
                    break
                elseif nk.bleach_fold_detected
                    _record_stage_contraction!(nk, false, it, d_first_stage, dmax, α_min_stage, ncauchy, tol;
                                               fail_reason = :bleach_fold, fail_row = worst_row)
                    return (converged = false, niters = it, dmax = dmax, trueres = trueres, ncauchy = ncauchy)
                end
            end
            if !accepted && trueres <= _rescue_limit(tol) && _admissible_convection(st, L, cfg, sc_it, tol)
                d_ret = min(dmax, prev_dmax, 0.25 * tol)
                if cfg.solver.correct_thermal_groups && old.lines !== nothing && u_grid_prescribed === nothing
                    nk.step_check = StepCheck(row_mer, sc_it.rad_therm, trace_x_weight, max(10.0 * tol, 1.0e-8))
                end
                _record_stage_contraction!(nk, true, it, d_first_stage, d_ret, α_min_stage, ncauchy, tol;
                                           d_second = d_second_stage)
                return (converged = true, niters = it, dmax = d_ret, trueres = trueres, ncauchy = ncauchy)
            end
            # Chamberlain-Powell-Lemaréchal-Pedersen (1982) Nonmonotone Watchdog for curved Maratos valleys:
            if cfg.solver.use_krylov && !is_polish_ls && !did_crease && ncauchy == 0
                if wd.active && (!accepted || (α_ls_cur <= 0.25 && merit1_acc > 0.90 * merit0))
                    if _eval_ftb_wd_cand!(wd, st_try, st, nk, δ_zero, sc_it, old, cfg, bc, L, dt, θ,
                                          dmax_exp, trace_x_weight, underflow_guard, u_grid_prescribed,
                                          tpre_it, row_mer, w_row) &&
                       wd.m_cand <= min(5.0e-1, 400.0 * wd.merit_ref)
                        copyto!(st, wd.st_cand)
                        copyto!(nk.R_try, wd.R_cand)
                        accepted    = true
                        did_wd_step = true
                        α_acc       = wd.α_cand
                        merit1_acc  = wd.m_cand
                        dmax_acc    = wd.dmax_cand
                        dmax_qs_acc = wd.dqs_cand
                    end
                elseif !wd.active && it >= 2 && wd.n_rollbacks == 0 && (maxit - it) >= 4 &&
                       trueres > 2.0 * tol && isfinite(merit0) && merit0 <= 1.0e-1 &&
                       (!accepted || (prev_ls_ratio <= 0.25 && α_ls_cur <= 0.125 && merit1_acc > 0.90 * merit0))
                    if _eval_ftb_wd_cand!(wd, st_try, st, nk, δ_zero, sc_it, old, cfg, bc, L, dt, θ,
                                          dmax_exp, trace_x_weight, underflow_guard, u_grid_prescribed,
                                          tpre_it, row_mer, w_row) &&
                       wd.m_cand <= min(5.0e-1, 400.0 * merit0)
                        copyto!(wd.st_wd, wd.st_pre_it)
                        wd.merit_ref   = merit0
                        wd.trueres_ref = trueres
                        wd.active      = true
                        wd.steps_left  = 6
                        copyto!(st, wd.st_cand)
                        copyto!(nk.R_try, wd.R_cand)
                        accepted    = true
                        did_wd_step = true
                        did_crease  = false
                        α_acc       = wd.α_cand
                        merit1_acc  = wd.m_cand
                        dmax_acc    = wd.dmax_cand
                        dmax_qs_acc = wd.dqs_cand
                    end
                end
            end
            if accepted
                break
            end

            # (2) Newton backtracking exhausted on a fresh band: Cauchy steepest-descent fallback
            ncauchy += 1
            did_cauchy = true
            cres = _try_cauchy_fallback!(st, st_try, nk, δ_zero, sc_it, old, cfg, bc, L,
                                         dt, θ, trueres, tol, merit0, trace_x_weight, underflow_guard,
                                         u_grid_prescribed, eos_nuc_pre, tpre_it, row_mer, w_row, ω_mer)
            isfinite(cres.dmax) && (dmax = cres.dmax)
            if cres.accepted
                accepted    = true
                α_acc       = cres.α_acc
                merit1_acc  = cres.merit1_acc
                dmax_acc    = cres.dmax_acc
                dmax_qs_acc = cres.dmax_acc
            end
            break
        end

        if !accepted
            if wd.active
                copyto!(st, wd.st_wd)
                wd.active       = false
                wd.steps_left   = 0
                wd.n_rollbacks += 1
                force_reassemble = true
                n_stag_cauchy = 0
                n_stag_fold   = 0
                warm_pre      = nothing
                if use_lcache
                    trial_pre_cur = LRespCache(st.nz)
                end
                continue
            end
            if trueres <= _rescue_limit(tol)
                if _admissible_convection(st, L, cfg, sc_it, tol)
                    d_ret = min(dmax, prev_dmax, 0.25 * tol)
                    if cfg.solver.correct_thermal_groups && old.lines !== nothing && u_grid_prescribed === nothing
                        nk.step_check = StepCheck(row_mer, sc_it.rad_therm, trace_x_weight, max(10.0 * tol, 1.0e-8))
                    end
                    _record_stage_contraction!(nk, true, it, d_first_stage, d_ret, α_min_stage, ncauchy, tol;
                                               d_second = d_second_stage)
                    return (converged = true, niters = it, dmax = d_ret, trueres = trueres, ncauchy = ncauchy)
                end
            end
            _record_stage_contraction!(nk, false, it, d_first_stage, dmax, α_min_stage, ncauchy, tol;
                                       fail_reason = :ls_cauchy_fail, fail_row = worst_row)
            return (converged = false, niters = it, dmax = dmax, trueres = trueres, ncauchy = ncauchy)
        end
        if did_bleach_it
            force_reassemble = true
            n_stag_cauchy    = 0
            n_stag_fold      = 0
            best_merit       = Inf
            best_merit_it    = it
            merit_it3        = Inf
            merit_ref_it     = it + 2
            warm_pre         = nothing
            if use_lcache
                trial_pre_cur = LRespCache(st.nz)
            end
            continue
        end
        if use_lcache
            warm_pre, trial_pre_cur = trial_pre_cur, (eos_nuc_pre::LRespCache)
        end

        !isempty(w_prev_it) && copyto!(w_prev_it, wd.st_pre_it.w)
        prev_prev_dmax    = (it == 1) ? Inf : prev_dmax
        prev_prev_dmax_qs = (it == 1) ? Inf : prev_dmax_qs
        prev_prev_alpha   = (it == 1) ? 1.0 : prev_alpha
        α_ls_eff          = (did_wd_step || did_crease || did_twostep_soc) ? 1.0 : clamp(α_acc / max(α_init_it, 1.0e-30), 0.0, 1.0)
        prev_alpha        = α_acc
        prev_ls_ratio     = α_ls_eff
        α_min_stage       = min(α_min_stage, α_ls_eff)
        it == 2 && (d_second_stage = dmax_acc)
        prev_dmax         = dmax_acc
        prev_dmax_qs      = isfinite(dmax_qs_acc) ? dmax_qs_acc : dmax_acc
        prev_merit_ratio  = merit1_acc / max(merit0, 1.0e-300)
        prev_merit1       = merit1_acc
        prev_gmres_iters  = gmres_it
        !did_wd_step && prev_merit_ratio < 0.5 && (n_soc_fails = 0)
        force_reassemble  = did_cauchy || did_crease || did_ynuc_polish || did_twostep_soc || wd.active || did_wd_step
        is_creeping_fold = !wd.active && !did_crease && trueres > max(tol, 1.0e-10) &&
                           ((did_cauchy  && (dmax_acc < 1.0e-3 || prev_merit_ratio > 0.985)) ||
                            (!did_cauchy && α_acc < 1.6e-2 && prev_merit_ratio > 0.985) ||
                            (!did_cauchy && it >= 3 && α_acc < 0.10 && prev_prev_alpha < 0.10 && prev_merit_ratio > 0.90))
        if is_creeping_fold
            is_polish_cf = tol_override > 0.0 && tol_override < cfg.solver.newton_tol
            if n_bleach_lifts < 5 && it >= last_bleach_lift_it + 2 && it >= 2 && !is_polish_cf && trueres > tol
                if _lift_bleaching_ifront_guess!(st, old, nk, cfg, L, dt, θ, underflow_guard;
                                                 sc_it, bc, δ_zero, u_grid_prescribed, row_mer, w_row, merit0 = merit1_acc, bleach_lifted_mask)
                    n_bleach_lifts     += 1
                    last_bleach_lift_it = it
                    n_bleach_lifts >= 2 && (maxit_eff = min(maxit + 6 * (n_bleach_lifts - 1), maxit + 18))
                    force_reassemble    = true
                    n_stag_cauchy       = 0
                    n_stag_fold         = 0
                    best_merit          = Inf
                    best_merit_it       = it
                    merit_it3           = Inf
                    merit_ref_it        = it + 2
                    warm_pre            = nothing
                    if use_lcache
                        trial_pre_cur = LRespCache(st.nz)
                    end
                    continue
                elseif nk.bleach_fold_detected
                    _record_stage_contraction!(nk, false, it, d_first_stage, dmax_acc, α_min_stage, ncauchy, tol;
                                               fail_reason = :bleach_fold, fail_row = worst_row)
                    return (converged = false, niters = it, dmax = dmax_acc, trueres = trueres, ncauchy = ncauchy)
                end
            end
            if it >= 4 && prev_merit_ratio > 0.985 &&
               (did_cauchy || (α_acc < 1.0e-3 && dmax_acc < 1.0e-3 && trueres > max(100.0 * tol, 1.0e-4)))
                n_stag_fold += 1
                if n_stag_fold >= 3
                    _record_stage_contraction!(nk, false, it, d_first_stage, dmax_acc, α_min_stage, ncauchy, tol;
                                               fail_reason = :stag_fold, fail_row = worst_row)
                    return (converged = false, niters = it, dmax = dmax_acc, trueres = trueres, ncauchy = ncauchy)
                end
            end
        else
            n_stag_fold = 0
        end
        it == merit_ref_it && (merit_it3 = merit1_acc)
        creep_stall = !wd.active && !did_crease && it >= merit_ref_it + 8 &&
                      isfinite(merit_it3) && merit1_acc > 0.35 * merit_it3 &&
                      α_acc < 0.25 && trueres > max(1.0e4 * tol, 1.0e-2)
        if merit1_acc < 0.85 * best_merit && !creep_stall
            best_merit    = merit1_acc
            best_merit_it = it
        elseif !wd.active && !did_crease &&
               (creep_stall ||
                (ncauchy > 0 && it >= 9 && (it - best_merit_it) >= 4 && trueres > max(1.0e3 * tol, 1.0e-3)) ||
                (it >= 14 && (it - best_merit_it) >= 6 && trueres > max(5.0e3 * tol, 5.0e-3)) ||
                (it >= 9 && (it - best_merit_it) >= 5 && α_acc < 1.0e-2 && trueres > max(5.0e4 * tol, 5.0e-2)))
            if n_bleach_lifts < 5 && it >= last_bleach_lift_it + 2 &&
               _lift_bleaching_ifront_guess!(st, old, nk, cfg, L, dt, θ, underflow_guard;
                                             sc_it, bc, δ_zero, u_grid_prescribed, row_mer, w_row, merit0 = merit1_acc, bleach_lifted_mask)
                n_bleach_lifts     += 1
                last_bleach_lift_it = it
                n_bleach_lifts >= 2 && (maxit_eff = min(maxit + 6 * (n_bleach_lifts - 1), maxit + 18))
                force_reassemble    = true
                n_stag_cauchy       = 0
                n_stag_fold         = 0
                best_merit          = Inf
                best_merit_it       = it
                merit_it3           = Inf
                merit_ref_it        = it + 2
                warm_pre            = nothing
                if use_lcache
                    trial_pre_cur = LRespCache(st.nz)
                end
                continue
            end
            _record_stage_contraction!(nk, false, it, d_first_stage, dmax_acc, α_min_stage, ncauchy, tol;
                                       fail_reason = :stag_merit, fail_row = worst_row)
            return (converged = false, niters = it, dmax = dmax_acc, trueres = trueres, ncauchy = ncauchy)
        end

        # `nk.R_try` already holds the exact residual at the accepted `st` (`δ = 0`, independent of `sc`).
        # Never declare step-size convergence (`dmax_acc <= tol`) on a Cauchy steepest-descent fallback or
        # tiny FB crease-release step unless the full undiluted residual norm itself is `<= max(0.5 * tol, 1e-10)`.
        is_polish_conv = tol_override > 0.0 && tol_override < cfg.solver.newton_tol
        is_rescue_step = did_cauchy || did_crease
        step_conv = (!is_rescue_step && dmax_acc <= tol)
        qs_conv   = (!is_rescue_step && it >= 2 && dmax_qs_acc <= tol &&
                     merit1_acc <= (is_polish_conv ? max(0.5 * tol, 1.0e-14) : max(2.0 * tol, 1.0e-9)))
        fast_res_conv = (!is_rescue_step && it == 1 && α_acc == 1.0 &&
                         dmax_acc <= min(1.0e-3, 50.0 * tol) &&
                         merit1_acc <= min(0.02 * tol, 1.0e-8))
        res_conv  = (is_rescue_step && merit1_acc <= (is_polish_conv ? max(0.5 * tol, 1.0e-14) : max(2.0 * tol, 1.0e-9)))
        if step_conv || qs_conv || fast_res_conv || res_conv
            tr_f = _final_merit(st,L,trace_x_weight,nk.R_try,row_mer)
            tr_cap = step_conv ? (is_polish_conv ? max(2.0 * tol, 1.0e-13) : max(10.0 * tol, 1.0e-8)) :
                     (qs_conv  ? (is_polish_conv ? max(0.25 * tol, 1.0e-14) : max(0.25 * tol, 1.0e-12)) :
                     (fast_res_conv ? min(0.02 * tol, 1.0e-8) : _rescue_limit(tol)))
            if wd.active
                tr_cap = min(tr_cap, wd.trueres_ref, is_polish_conv ? max(0.25 * tol, 1.0e-14) : max(0.25 * tol, 1.0e-12))
            end
            if tr_f <= tr_cap
                if _admissible_convection(st, L, cfg, sc_it, tol)
                    d_ret = (qs_conv && !step_conv) ? dmax_qs_acc : (step_conv ? dmax_acc : min(dmax_acc, 0.25 * tol))
                    if cfg.solver.correct_thermal_groups && old.lines !== nothing && u_grid_prescribed === nothing
                        nk.step_check = StepCheck(row_mer, sc_it.rad_therm, trace_x_weight, max(tr_cap, 10.0 * cfg.solver.newton_tol, 1.0e-8))
                    end
                    _record_stage_contraction!(nk, true, it, d_first_stage, d_ret, α_min_stage, ncauchy, tol;
                                               d_second = d_second_stage)
                    return (converged = true, niters = it, dmax = d_ret, trueres = tr_f, ncauchy = ncauchy)
                end
            end
            if step_conv
                force_reassemble = true
            end
        end
        if wd.active
            if merit1_acc <= (1.0 - 1.0e-4) * wd.merit_ref
                wd.active     = false
                wd.steps_left = 0
            else
                wd.steps_left -= 1
                if wd.steps_left <= 0
                    copyto!(st, wd.st_wd)
                    wd.active        = false
                    wd.n_rollbacks  += 1
                    force_reassemble = true
                    n_stag_cauchy    = 0
                    n_stag_fold      = 0
                    warm_pre         = nothing
                    if use_lcache
                        trial_pre_cur = LRespCache(st.nz)
                    end
                    continue
                end
            end
        end
        # Give the updated state its normal convergence check first.
        n_stag_cauchy = _cauchy_streak(n_stag_cauchy,did_cauchy,dmax_acc,trueres,tol)
        if n_stag_cauchy >= 2
            _record_stage_contraction!(nk, false, it, d_first_stage, dmax_acc, α_min_stage, ncauchy, tol;
                                       fail_reason = :stag_cauchy, fail_row = worst_row)
            return (converged = false, niters = it, dmax = dmax_acc, trueres = trueres, ncauchy = ncauchy)
        end
    end
    d_last = isfinite(prev_dmax) ? prev_dmax : dmax
    _record_stage_contraction!(nk, false, maxit_eff, d_first_stage, d_last, α_min_stage, ncauchy, tol;
                               fail_reason = :max_iter, fail_row = worst_row)
    return (converged = false, niters = maxit_eff, dmax = d_last, trueres = trueres, ncauchy = ncauchy)
end

include("JacobianChecks.jl")
export NKWorkspace, jv_ad!, assemble_band!, gmres_solve!, newton_solve!, nkcheck

end # module NewtonKrylov
