"""
Hard CI Gate 1 (`nkcheck`): verify ForwardDiff `J·v` against central finite differences
`(R(ε v) - R(-ε v)) / (2ε)` on EVERY equation and EVERY zone, plus AD repeatability!

- Evaluates `jv_ad!` 3× on the same state and measures `ad_repeat_err` (must be `0.0` bit-identical).
- Scans `eps_list` (default `(1e-3, 1e-4, 1e-5, 1e-6, 1e-7, 1e-8, 1e-9)`), taking the per-row
  minimum over `ε` (`max_rel_err`, v1 `mineps` gate) AND verifying that every row reaches
  `< plateau_tol` (default `1e-5`) across at least two consecutive `ε` decades (`plateau_ok`,
  `two_dec_err`), distinguishing genuine AD defects from isolated FD cancellation.

Returns `(max_rel_err, worst_eq, worst_block, per_eq_max, ad_repeat_err, two_dec_err, plateau_ok)`.
"""
function nkcheck(st::SimState, old::OldStageData, cfg::TitanConfig, bc::BoundarySpec,
                 dt::Float64, θ::Float64;
                 eps_list = (1e-3, 1e-4, 1e-5, 1e-6, 1e-7, 1e-8, 1e-9),
                 plateau_tol::Float64 = 1e-5,
                 fixed_dofs::AbstractVector{Int} = Int[],
                 u_grid_prescribed = nothing)
    L = EqLayout(cfg)
    nb = st.nz + 1
    n = L.neqn * nb
    sc = compute_scales(st, cfg)

    # Deterministic smooth non-zero probe direction v
    v = [0.7 * sin(1.3 * i + 0.5) + 0.3 * cos(0.7 * i) for i in 1:n]
    # Dirichlet unknowns (e.g. u_1 at a regular centre) are not perturbed: the probe direction has no component on them
    v[fixed_dofs] .= 0.0
    v ./= norm(v)

    # AD repeatability check: 3 identical calls must be bit-identical (zero state leakage!)
    Jv_ad  = zeros(Float64, n)
    Jv_ad2 = zeros(Float64, n)
    Jv_ad3 = zeros(Float64, n)
    jv_ad!(Jv_ad,  v, st, old, sc, cfg, bc, L, dt, θ; u_grid_prescribed)
    jv_ad!(Jv_ad2, v, st, old, sc, cfg, bc, L, dt, θ; u_grid_prescribed)
    jv_ad!(Jv_ad3, v, st, old, sc, cfg, bc, L, dt, θ; u_grid_prescribed)
    all(v -> all(isfinite, v), (Jv_ad, Jv_ad2, Jv_ad3)) ||
        error("Non-finite AD Jacobian product in nkcheck")
    ad_repeat_err = 0.0
    @inbounds for i in 1:n
        d = max(abs(Jv_ad[i] - Jv_ad2[i]), abs(Jv_ad2[i] - Jv_ad3[i]))
        d > ad_repeat_err && (ad_repeat_err = d)
    end

    Rp = zeros(Float64, n)
    Rm = zeros(Float64, n)
    neps = length(eps_list)
    row_errs = Matrix{Float64}(undef, n, neps)
    best_row_err = fill(Inf, n)
    per_eq_scale = zeros(Float64, L.neqn)
    for kb in 1:nb, eq in 1:L.neqn
        idx = (kb - 1) * L.neqn + eq
        s = abs(Jv_ad[idx])
        s > per_eq_scale[eq] && (per_eq_scale[eq] = s)
    end

    for (ie, eps) in enumerate(eps_list)
        residual!(Rp,  eps .* v, st, old, sc, cfg, bc, L, dt, θ; u_grid_prescribed)
        residual!(Rm, -eps .* v, st, old, sc, cfg, bc, L, dt, θ; u_grid_prescribed)
        @inbounds for kb in 1:nb, eq in 1:L.neqn
            idx = (kb - 1) * L.neqn + eq
            jv_fd = (Rp[idx] - Rm[idx]) / (2.0 * eps)
            denom = max(abs(Jv_ad[idx]), abs(jv_fd), 1e-10 * per_eq_scale[eq], 1e-30)
            err = abs(Jv_ad[idx] - jv_fd) / denom
            isfinite(err) || (err = Inf)
            row_errs[idx, ie] = err
            err < best_row_err[idx] && (best_row_err[idx] = err)
        end
    end

    per_eq_max = zeros(Float64, L.neqn)
    max_err = 0.0
    worst_eq = 0
    worst_kb = 0
    two_dec_err = 0.0
    for kb in 1:nb, eq in 1:L.neqn
        idx = (kb - 1) * L.neqn + eq
        err = best_row_err[idx]
        err > per_eq_max[eq] && (per_eq_max[eq] = err)
        if err > max_err
            max_err = err
            worst_eq = eq
            worst_kb = kb
        end
        # Best two-consecutive-decade plateau error for this row
        best_pair = neps >= 2 ? minimum(max(row_errs[idx, ie], row_errs[idx, ie + 1]) for ie in 1:(neps - 1)) : err
        best_pair > two_dec_err && (two_dec_err = best_pair)
    end
    plateau_ok = (two_dec_err <= plateau_tol) && (ad_repeat_err == 0.0)
    return (max_rel_err = max_err, worst_eq = worst_eq, worst_block = worst_kb,
            per_eq_max = per_eq_max, ad_repeat_err = ad_repeat_err,
            two_dec_err = two_dec_err, plateau_ok = plateau_ok, row_err = best_row_err)
end
